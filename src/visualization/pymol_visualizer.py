"""
PyMOL Visualization Interface
Provides automated PyMOL visualization for drug-protein interactions
"""

import os
import subprocess
import tempfile
from typing import List, Dict, Optional, Tuple
import logging

class PyMOLVisualizer:
    """
    Interface for PyMOL molecular visualization
    """
    
    def __init__(self, pymol_path: Optional[str] = None):
        """
        Initialize PyMOL visualizer
        
        Args:
            pymol_path: Path to PyMOL executable
        """
        self.pymol_path = pymol_path or self._find_pymol()
        self.logger = logging.getLogger(__name__)
        
    def _find_pymol(self) -> Optional[str]:
        """
        Find PyMOL executable
        """
        # Try common PyMOL commands
        pymol_commands = ['pymol', 'PyMOL', 'pymol.exe']
        
        for cmd in pymol_commands:
            try:
                # Use shutil.which instead of subprocess for cross-platform compatibility
                import shutil
                if shutil.which(cmd):
                    return cmd
            except:
                continue
        
        # Try common installation paths
        common_paths = [
            '/usr/local/bin/pymol',
            '/usr/bin/pymol',
            'C:\\Program Files\\PyMOL\\PyMOL\\pymol.exe',
            'C:\\PyMOL\\pymol.exe'
        ]
        
        for path in common_paths:
            if os.path.exists(path):
                return path
        
        return None
    
    def is_available(self) -> bool:
        """
        Check if PyMOL is available
        """
        if not self.pymol_path:
            return False
        
        try:
            # Try to run PyMOL in quiet mode
            result = subprocess.run([self.pymol_path, '-c', '-q'], 
                                  input='quit\n', text=True,
                                  capture_output=True, timeout=10)
            return result.returncode == 0
        except:
            return False
    
    def visualize_docking_results(self, protein_file: str, ligand_poses: List[str],
                                pockets: List[Dict], output_dir: str,
                                session_name: str = "docking_results") -> str:
        """
        Create PyMOL visualization of docking results
        
        Args:
            protein_file: Path to protein PDB file
            ligand_poses: List of paths to ligand pose files
            pockets: List of detected pockets
            output_dir: Output directory for PyMOL files
            session_name: Name for PyMOL session
            
        Returns:
            Path to PyMOL session file
        """
        if not self.is_available():
            raise RuntimeError("PyMOL is not available")
        
        os.makedirs(output_dir, exist_ok=True)
        
        # Create PyMOL script
        script_path = os.path.join(output_dir, f"{session_name}.pml")
        session_path = os.path.join(output_dir, f"{session_name}.pse")
        
        script_content = self._generate_pymol_script(
            protein_file, ligand_poses, pockets, session_path
        )
        
        with open(script_path, 'w') as f:
            f.write(script_content)
        
        # Run PyMOL script
        try:
            result = subprocess.run([self.pymol_path, '-c', script_path],
                                  capture_output=True, text=True, timeout=120)
            
            if result.returncode != 0:
                self.logger.error(f"PyMOL script failed: {result.stderr}")
                return None
            
            self.logger.info(f"PyMOL session created: {session_path}")
            return session_path
            
        except subprocess.TimeoutExpired:
            self.logger.error("PyMOL visualization timed out")
            return None
        except Exception as e:
            self.logger.error(f"PyMOL visualization failed: {e}")
            return None
    
    def _generate_pymol_script(self, protein_file: str, ligand_poses: List[str],
                             pockets: List[Dict], session_path: str) -> str:
        """
        Generate PyMOL script for visualization
        """
        script_lines = [
            "# PyMOL script for drug-protein interaction visualization",
            "# Generated automatically",
            "",
            "# Clear everything",
            "delete all",
            "bg_color white",
            "",
            "# Load protein",
            f"load {protein_file}, protein",
            "",
            "# Style protein",
            "hide everything, protein",
            "show cartoon, protein",
            "color gray80, protein",
            "",
            "# Show binding site residues",
            "select binding_site, none",
        ]
        
        # Add binding site residues from pockets
        for i, pocket in enumerate(pockets[:3]):  # Show top 3 pockets
            residues = pocket.get('residues', [])
            if residues:
                residue_selection = ' or '.join([f"resi {res.split(':')[1][3:]}" for res in residues[:10]])
                script_lines.extend([
                    f"select pocket_{i+1}_residues, {residue_selection}",
                    f"show sticks, pocket_{i+1}_residues",
                    f"color {'red' if i == 0 else 'orange' if i == 1 else 'yellow'}, pocket_{i+1}_residues",
                ])
        
        script_lines.extend([
            "",
            "# Load and style ligand poses",
        ])
        
        # Add ligand poses
        for i, pose_file in enumerate(ligand_poses[:5]):  # Show top 5 poses
            pose_name = f"ligand_pose_{i+1}"
            script_lines.extend([
                f"load {pose_file}, {pose_name}",
                f"show sticks, {pose_name}",
                f"color {'green' if i == 0 else 'cyan' if i == 1 else 'magenta'}, {pose_name}",
                f"util.cbag {pose_name}",  # Color by atom type
            ])
        
        # Add pocket visualization
        script_lines.extend([
            "",
            "# Visualize binding pockets",
        ])
        
        for i, pocket in enumerate(pockets[:3]):
            center = pocket.get('center', [0, 0, 0])
            dimensions = pocket.get('dimensions', [10, 10, 10])
            
            # Create pseudoatom at pocket center
            script_lines.extend([
                f"pseudoatom pocket_{i+1}_center, pos=[{center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}]",
                f"show spheres, pocket_{i+1}_center",
                f"color {'red' if i == 0 else 'orange' if i == 1 else 'yellow'}, pocket_{i+1}_center",
                f"set sphere_scale, 0.5, pocket_{i+1}_center",
            ])
        
        # Add final styling and save
        script_lines.extend([
            "",
            "# Final styling",
            "set stick_radius, 0.15",
            "set sphere_scale, 0.25",
            "set transparency, 0.3, protein",
            "",
            "# Center view",
            "zoom all",
            "center",
            "",
            "# Save session",
            f"save {session_path}",
            "",
            "# Quit PyMOL",
            "quit",
        ])
        
        return '\n'.join(script_lines)
    
    def create_interaction_map(self, protein_file: str, ligand_file: str,
                             interactions: List[Dict], output_dir: str) -> str:
        """
        Create detailed interaction map visualization
        
        Args:
            protein_file: Path to protein file
            ligand_file: Path to ligand file
            interactions: List of protein-ligand interactions
            output_dir: Output directory
            
        Returns:
            Path to PyMOL session file
        """
        os.makedirs(output_dir, exist_ok=True)
        
        script_path = os.path.join(output_dir, "interaction_map.pml")
        session_path = os.path.join(output_dir, "interaction_map.pse")
        
        script_lines = [
            "# Detailed interaction map",
            "delete all",
            "bg_color white",
            "",
            f"load {protein_file}, protein",
            f"load {ligand_file}, ligand",
            "",
            "# Style protein and ligand",
            "hide everything",
            "show cartoon, protein",
            "show sticks, ligand",
            "color gray80, protein",
            "util.cbag ligand",
            "",
        ]
        
        # Add interactions
        for i, interaction in enumerate(interactions):
            int_type = interaction.get('type', 'unknown')
            residue = interaction.get('residue', '')
            distance = interaction.get('distance', 0.0)
            
            if int_type == 'hydrogen_bond':
                script_lines.extend([
                    f"# Hydrogen bond with {residue}",
                    f"select hb_residue_{i}, resi {residue.split()[1]} and name N+O",
                    f"show sticks, hb_residue_{i}",
                    f"color red, hb_residue_{i}",
                ])
            elif int_type == 'hydrophobic':
                script_lines.extend([
                    f"# Hydrophobic interaction with {residue}",
                    f"select hydro_residue_{i}, resi {residue.split()[1]}",
                    f"show sticks, hydro_residue_{i}",
                    f"color orange, hydro_residue_{i}",
                ])
        
        script_lines.extend([
            "",
            "# Show binding site surface",
            "select binding_site, byres (ligand around 5.0)",
            "show surface, binding_site",
            "set transparency, 0.7, binding_site",
            "",
            "zoom ligand",
            f"save {session_path}",
            "quit"
        ])
        
        with open(script_path, 'w') as f:
            f.write('\n'.join(script_lines))
        
        # Run script
        try:
            subprocess.run([self.pymol_path, '-c', script_path],
                         capture_output=True, timeout=60)
            return session_path
        except Exception as e:
            self.logger.error(f"Interaction map creation failed: {e}")
            return None
    
    def create_pocket_comparison(self, protein_file: str, pockets: List[Dict],
                               output_dir: str) -> str:
        """
        Create visualization comparing multiple pockets
        
        Args:
            protein_file: Path to protein file
            pockets: List of detected pockets
            output_dir: Output directory
            
        Returns:
            Path to PyMOL session file
        """
        os.makedirs(output_dir, exist_ok=True)
        
        script_path = os.path.join(output_dir, "pocket_comparison.pml")
        session_path = os.path.join(output_dir, "pocket_comparison.pse")
        
        script_lines = [
            "# Pocket comparison visualization",
            "delete all",
            "bg_color white",
            "",
            f"load {protein_file}, protein",
            "hide everything, protein",
            "show cartoon, protein",
            "color gray90, protein",
            "",
        ]
        
        colors = ['red', 'blue', 'green', 'yellow', 'orange', 'purple', 'cyan']
        
        for i, pocket in enumerate(pockets[:7]):  # Show up to 7 pockets
            color = colors[i % len(colors)]
            center = pocket.get('center', [0, 0, 0])
            volume = pocket.get('volume', 0)
            
            script_lines.extend([
                f"# Pocket {i+1} (Volume: {volume:.1f})",
                f"pseudoatom pocket_{i+1}, pos=[{center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}]",
                f"show spheres, pocket_{i+1}",
                f"color {color}, pocket_{i+1}",
                f"set sphere_scale, {min(0.8, volume/1000.0 + 0.2):.2f}, pocket_{i+1}",
                "",
                f"# Show pocket residues",
                f"select pocket_{i+1}_residues, byres (pocket_{i+1} around 8.0)",
                f"show sticks, pocket_{i+1}_residues and sidechain",
                f"color {color}, pocket_{i+1}_residues",
                "",
            ])
        
        script_lines.extend([
            "set stick_radius, 0.1",
            "set transparency, 0.5, protein",
            "zoom all",
            f"save {session_path}",
            "quit"
        ])
        
        with open(script_path, 'w') as f:
            f.write('\n'.join(script_lines))
        
        try:
            subprocess.run([self.pymol_path, '-c', script_path],
                         capture_output=True, timeout=60)
            return session_path
        except Exception as e:
            self.logger.error(f"Pocket comparison creation failed: {e}")
            return None
    
    def export_images(self, session_file: str, output_dir: str, 
                     views: List[str] = None) -> List[str]:
        """
        Export high-quality images from PyMOL session
        
        Args:
            session_file: Path to PyMOL session file
            output_dir: Output directory for images
            views: List of view orientations ('front', 'side', 'top')
            
        Returns:
            List of exported image paths
        """
        if views is None:
            views = ['front', 'side']
        
        os.makedirs(output_dir, exist_ok=True)
        image_paths = []
        
        for view in views:
            image_path = os.path.join(output_dir, f"view_{view}.png")
            
            script_lines = [
                f"load {session_file}",
                "set ray_opaque_background, off",
                "set ray_trace_mode, 1",
                "set antialias, 2",
            ]
            
            # Set view orientation
            if view == 'side':
                script_lines.append("rotate y, 90")
            elif view == 'top':
                script_lines.append("rotate x, 90")
            
            script_lines.extend([
                f"png {image_path}, width=1200, height=900, dpi=300, ray=1",
                "quit"
            ])
            
            script_path = os.path.join(output_dir, f"export_{view}.pml")
            with open(script_path, 'w') as f:
                f.write('\n'.join(script_lines))
            
            try:
                subprocess.run([self.pymol_path, '-c', script_path],
                             capture_output=True, timeout=120)
                if os.path.exists(image_path):
                    image_paths.append(image_path)
            except Exception as e:
                self.logger.error(f"Image export failed for {view}: {e}")
        
        return image_paths
