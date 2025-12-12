"""
AutoDock Vina Integration
Provides automated molecular docking with intelligent grid box estimation
"""

import os
import subprocess
import tempfile
import shutil
from typing import List, Dict, Optional, Tuple
import numpy as np
from Bio.PDB import PDBParser
import logging

class VinaDocking:
    """
    AutoDock Vina docking interface with automated grid box estimation
    """
    
    def __init__(self, vina_path: Optional[str] = None):
        """
        Initialize Vina docking
        
        Args:
            vina_path: Path to vina executable
        """
        self.vina_path = vina_path or self._find_vina()
        self.logger = logging.getLogger(__name__)
        
    def _find_vina(self) -> Optional[str]:
        """
        Find AutoDock Vina executable
        """
        # Try common names and paths
        vina_names = ['vina', 'autodock_vina', 'vina.exe']
        
        for name in vina_names:
            try:
                path = shutil.which(name)
                if path:
                    return path
            except:
                continue
        
        # Try common installation paths
        common_paths = [
            '/usr/local/bin/vina',
            '/usr/bin/vina',
            'C:\\Program Files\\AutoDock Vina\\vina.exe',
            'C:\\vina\\vina.exe'
        ]
        
        for path in common_paths:
            if os.path.exists(path):
                return path
        
        return None
    
    def is_available(self) -> bool:
        """
        Check if Vina is available
        """
        if not self.vina_path:
            return False
        
        try:
            result = subprocess.run([self.vina_path, '--help'], 
                                  capture_output=True, text=True, timeout=10)
            return result.returncode == 0
        except:
            return False
    
    def dock_ligand(self, protein_pdbqt: str, ligand_pdbqt: str, 
                   grid_box: Dict, output_dir: str, 
                   exhaustiveness: int = 8, num_modes: int = 9) -> Dict:
        """
        Perform molecular docking with Vina
        
        Args:
            protein_pdbqt: Path to protein PDBQT file
            ligand_pdbqt: Path to ligand PDBQT file
            grid_box: Grid box parameters (center_x, center_y, center_z, size_x, size_y, size_z)
            output_dir: Output directory for results
            exhaustiveness: Search exhaustiveness
            num_modes: Number of binding modes to generate
            
        Returns:
            Dictionary with docking results
        """
        if not self.is_available():
            raise RuntimeError("AutoDock Vina is not available")
        
        # Prepare output files
        output_pdbqt = os.path.join(output_dir, 'docked_ligand.pdbqt')
        log_file = os.path.join(output_dir, 'vina_log.txt')
        
        # Build Vina command
        cmd = [
            self.vina_path,
            '--receptor', protein_pdbqt,
            '--ligand', ligand_pdbqt,
            '--out', output_pdbqt,
            '--log', log_file,
            '--center_x', str(grid_box['center_x']),
            '--center_y', str(grid_box['center_y']),
            '--center_z', str(grid_box['center_z']),
            '--size_x', str(grid_box['size_x']),
            '--size_y', str(grid_box['size_y']),
            '--size_z', str(grid_box['size_z']),
            '--exhaustiveness', str(exhaustiveness),
            '--num_modes', str(num_modes)
        ]
        
        try:
            # Run Vina
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
            
            if result.returncode != 0:
                self.logger.error(f"Vina failed: {result.stderr}")
                return {'success': False, 'error': result.stderr}
            
            # Parse results
            docking_results = self._parse_vina_results(log_file, output_pdbqt)
            docking_results['success'] = True
            docking_results['grid_box'] = grid_box
            docking_results['output_pdbqt'] = output_pdbqt
            docking_results['log_file'] = log_file
            
            return docking_results
            
        except subprocess.TimeoutExpired:
            self.logger.error("Vina docking timed out")
            return {'success': False, 'error': 'Timeout'}
        except Exception as e:
            self.logger.error(f"Vina execution failed: {e}")
            return {'success': False, 'error': str(e)}
    
    def _parse_vina_results(self, log_file: str, output_pdbqt: str) -> Dict:
        """
        Parse Vina docking results
        """
        results = {
            'binding_modes': [],
            'best_affinity': None,
            'rmsd_values': []
        }
        
        # Parse log file for binding affinities
        if os.path.exists(log_file):
            try:
                with open(log_file, 'r') as f:
                    lines = f.readlines()
                
                parsing_results = False
                for line in lines:
                    line = line.strip()
                    
                    if 'mode |   affinity | dist from best mode' in line:
                        parsing_results = True
                        continue
                    
                    if parsing_results and line and not line.startswith('-'):
                        parts = line.split()
                        if len(parts) >= 3:
                            try:
                                mode = int(parts[0])
                                affinity = float(parts[1])
                                rmsd_lb = float(parts[2]) if len(parts) > 2 else 0.0
                                rmsd_ub = float(parts[3]) if len(parts) > 3 else 0.0
                                
                                results['binding_modes'].append({
                                    'mode': mode,
                                    'affinity': affinity,
                                    'rmsd_lb': rmsd_lb,
                                    'rmsd_ub': rmsd_ub
                                })
                                
                                if results['best_affinity'] is None or affinity < results['best_affinity']:
                                    results['best_affinity'] = affinity
                                    
                            except ValueError:
                                continue
                    
                    elif parsing_results and line.startswith('-'):
                        break
            
            except Exception as e:
                self.logger.error(f"Failed to parse log file: {e}")
        
        # Parse output PDBQT for coordinates
        if os.path.exists(output_pdbqt):
            results['poses'] = self._parse_pdbqt_poses(output_pdbqt)
        
        return results
    
    def _parse_pdbqt_poses(self, pdbqt_file: str) -> List[Dict]:
        """
        Parse PDBQT file to extract pose coordinates
        """
        poses = []
        current_pose = None
        
        try:
            with open(pdbqt_file, 'r') as f:
                lines = f.readlines()
            
            for line in lines:
                line = line.strip()
                
                if line.startswith('MODEL'):
                    if current_pose:
                        poses.append(current_pose)
                    current_pose = {
                        'model': int(line.split()[1]),
                        'atoms': []
                    }
                
                elif line.startswith('ATOM') or line.startswith('HETATM'):
                    if current_pose:
                        atom_info = {
                            'name': line[12:16].strip(),
                            'x': float(line[30:38]),
                            'y': float(line[38:46]),
                            'z': float(line[46:54]),
                            'element': line[77:79].strip() if len(line) > 77 else ''
                        }
                        current_pose['atoms'].append(atom_info)
                
                elif line.startswith('ENDMDL'):
                    if current_pose:
                        poses.append(current_pose)
                        current_pose = None
            
            if current_pose:
                poses.append(current_pose)
        
        except Exception as e:
            self.logger.error(f"Failed to parse PDBQT poses: {e}")
        
        return poses
    
    def dock_with_multiple_pockets(self, protein_pdbqt: str, ligand_pdbqt: str,
                                  pockets: List[Dict], output_dir: str) -> List[Dict]:
        """
        Dock ligand to multiple pockets and compare results
        
        Args:
            protein_pdbqt: Path to protein PDBQT file
            ligand_pdbqt: Path to ligand PDBQT file
            pockets: List of pocket dictionaries with grid box info
            output_dir: Output directory
            
        Returns:
            List of docking results for each pocket
        """
        results = []
        
        for i, pocket in enumerate(pockets):
            pocket_dir = os.path.join(output_dir, f'pocket_{i+1}')
            os.makedirs(pocket_dir, exist_ok=True)
            
            # Estimate grid box for this pocket
            from grid_box_estimator import GridBoxEstimator
            estimator = GridBoxEstimator()
            grid_box = estimator.estimate_from_pocket(pocket)
            
            # Perform docking
            result = self.dock_ligand(protein_pdbqt, ligand_pdbqt, 
                                    grid_box, pocket_dir)
            
            result['pocket_id'] = i + 1
            result['pocket_info'] = pocket
            results.append(result)
        
        # Sort by best affinity
        successful_results = [r for r in results if r.get('success', False)]
        successful_results.sort(key=lambda x: x.get('best_affinity', float('inf')))
        
        return results
    
    def prepare_protein_pdbqt(self, pdb_file: str, output_pdbqt: str) -> bool:
        """
        Prepare protein PDBQT file from PDB
        Uses Open Babel or MGLTools if available
        """
        try:
            # Try Open Babel first
            if shutil.which('obabel'):
                cmd = ['obabel', '-ipdb', pdb_file, '-opdbqt', '-O', output_pdbqt, 
                       '-p', '7.4']  # Add hydrogens at pH 7.4
                result = subprocess.run(cmd, capture_output=True, text=True)
                
                if result.returncode == 0 and os.path.exists(output_pdbqt):
                    return True
            
            # Try MGLTools prepare_receptor4.py
            prepare_receptor = shutil.which('prepare_receptor4.py')
            if prepare_receptor:
                cmd = ['python', prepare_receptor, '-r', pdb_file, '-o', output_pdbqt]
                result = subprocess.run(cmd, capture_output=True, text=True)
                
                if result.returncode == 0 and os.path.exists(output_pdbqt):
                    return True
            
            # Fallback: simple conversion (not ideal)
            self._simple_pdb_to_pdbqt(pdb_file, output_pdbqt)
            return os.path.exists(output_pdbqt)
            
        except Exception as e:
            self.logger.error(f"Failed to prepare protein PDBQT: {e}")
            return False
    
    def _simple_pdb_to_pdbqt(self, pdb_file: str, pdbqt_file: str):
        """
        Simple PDB to PDBQT conversion (fallback method)
        """
        try:
            with open(pdb_file, 'r') as f_in, open(pdbqt_file, 'w') as f_out:
                for line in f_in:
                    if line.startswith(('ATOM', 'HETATM')):
                        # Simple conversion - just copy ATOM/HETATM lines
                        # This is not ideal but works as a fallback
                        f_out.write(line)
                    elif line.startswith(('END', 'TER')):
                        f_out.write(line)
        except Exception as e:
            self.logger.error(f"Simple PDB to PDBQT conversion failed: {e}")
    
    def calculate_interaction_energy(self, protein_pdbqt: str, ligand_pose: Dict) -> float:
        """
        Calculate approximate interaction energy for a pose
        """
        # This is a simplified calculation
        # In practice, you might use more sophisticated energy functions
        try:
            # Load protein atoms
            protein_atoms = self._load_pdbqt_atoms(protein_pdbqt)
            ligand_atoms = ligand_pose.get('atoms', [])
            
            if not protein_atoms or not ligand_atoms:
                return 0.0
            
            # Calculate simple distance-based interaction energy
            total_energy = 0.0
            
            for lig_atom in ligand_atoms:
                lig_coord = np.array([lig_atom['x'], lig_atom['y'], lig_atom['z']])
                
                for prot_atom in protein_atoms:
                    prot_coord = np.array([prot_atom['x'], prot_atom['y'], prot_atom['z']])
                    distance = np.linalg.norm(lig_coord - prot_coord)
                    
                    if distance < 8.0:  # Only consider close contacts
                        # Simple Lennard-Jones-like potential
                        if distance > 1.0:  # Avoid division by zero
                            energy = -1.0 / distance**6 + 0.5 / distance**12
                            total_energy += energy
            
            return total_energy
            
        except Exception as e:
            self.logger.error(f"Energy calculation failed: {e}")
            return 0.0
    
    def _load_pdbqt_atoms(self, pdbqt_file: str) -> List[Dict]:
        """
        Load atom coordinates from PDBQT file
        """
        atoms = []
        
        try:
            with open(pdbqt_file, 'r') as f:
                for line in f:
                    if line.startswith(('ATOM', 'HETATM')):
                        atom = {
                            'name': line[12:16].strip(),
                            'x': float(line[30:38]),
                            'y': float(line[38:46]),
                            'z': float(line[46:54]),
                            'element': line[77:79].strip() if len(line) > 77 else ''
                        }
                        atoms.append(atom)
        except Exception as e:
            self.logger.error(f"Failed to load PDBQT atoms: {e}")
        
        return atoms
