"""
Ligand Preparation Module
Handles ligand file format conversion and preparation for docking
"""

import os
import subprocess
import shutil
import tempfile
from typing import Optional, List, Dict, Tuple
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
import logging

class LigandPreparation:
    """
    Handles ligand preparation for molecular docking
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
        
    def prepare_ligand_pdbqt(self, ligand_file: str, output_pdbqt: str, 
                           add_hydrogens: bool = True, generate_3d: bool = True) -> bool:
        """
        Prepare ligand PDBQT file from various input formats
        
        Args:
            ligand_file: Input ligand file (SDF, MOL, MOL2, PDB, etc.)
            output_pdbqt: Output PDBQT file path
            add_hydrogens: Whether to add hydrogens
            generate_3d: Whether to generate 3D coordinates
            
        Returns:
            Success status
        """
        try:
            # Try Open Babel first
            if self._prepare_with_obabel(ligand_file, output_pdbqt, add_hydrogens):
                return True
            
            # Try RDKit
            if self._prepare_with_rdkit(ligand_file, output_pdbqt, add_hydrogens, generate_3d):
                return True
            
            # Try MGLTools
            if self._prepare_with_mgltools(ligand_file, output_pdbqt):
                return True
            
            self.logger.error("All ligand preparation methods failed")
            return False
            
        except Exception as e:
            self.logger.error(f"Ligand preparation failed: {e}")
            return False
    
    def _prepare_with_obabel(self, input_file: str, output_pdbqt: str, 
                           add_hydrogens: bool) -> bool:
        """
        Prepare ligand using Open Babel
        """
        if not shutil.which('obabel'):
            return False
        
        try:
            cmd = ['obabel', input_file, '-O', output_pdbqt]
            
            if add_hydrogens:
                cmd.extend(['-h'])  # Add hydrogens
            
            # Add partial charges
            cmd.extend(['--partialcharge', 'gasteiger'])
            
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode == 0 and os.path.exists(output_pdbqt):
                self.logger.info("Ligand prepared successfully with Open Babel")
                return True
            else:
                self.logger.warning(f"Open Babel failed: {result.stderr}")
                return False
                
        except Exception as e:
            self.logger.warning(f"Open Babel preparation failed: {e}")
            return False
    
    def _prepare_with_rdkit(self, input_file: str, output_pdbqt: str, 
                          add_hydrogens: bool, generate_3d: bool) -> bool:
        """
        Prepare ligand using RDKit
        """
        try:
            # Read molecule
            if input_file.lower().endswith('.sdf'):
                mol = Chem.SDMolSupplier(input_file)[0]
            elif input_file.lower().endswith('.mol'):
                mol = Chem.MolFromMolFile(input_file)
            elif input_file.lower().endswith('.mol2'):
                mol = Chem.MolFromMol2File(input_file)
            elif input_file.lower().endswith('.pdb'):
                mol = Chem.MolFromPDBFile(input_file)
            else:
                # Try to infer format
                mol = Chem.MolFromMolFile(input_file)
            
            if mol is None:
                return False
            
            # Add hydrogens
            if add_hydrogens:
                mol = Chem.AddHs(mol)
            
            # Generate 3D coordinates
            if generate_3d:
                AllChem.EmbedMolecule(mol, randomSeed=42)
                AllChem.MMFFOptimizeMolecule(mol)
            
            # Convert to PDBQT format
            # This is a simplified conversion - ideally use proper tools
            self._rdkit_mol_to_pdbqt(mol, output_pdbqt)
            
            if os.path.exists(output_pdbqt):
                self.logger.info("Ligand prepared successfully with RDKit")
                return True
            
        except Exception as e:
            self.logger.warning(f"RDKit preparation failed: {e}")
        
        return False
    
    def _rdkit_mol_to_pdbqt(self, mol: Chem.Mol, output_pdbqt: str):
        """
        Convert RDKit molecule to PDBQT format (simplified)
        """
        # This is a basic conversion - for production use proper tools
        conf = mol.GetConformer()
        
        with open(output_pdbqt, 'w') as f:
            f.write("REMARK  Ligand prepared with RDKit\n")
            
            for i, atom in enumerate(mol.GetAtoms()):
                pos = conf.GetAtomPosition(i)
                
                # Simple PDBQT format
                line = f"HETATM{i+1:5d}  {atom.GetSymbol():<3s} LIG A   1    " \
                       f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00    " \
                       f"{atom.GetSymbol():>2s}\n"
                f.write(line)
            
            f.write("END\n")
    
    def _prepare_with_mgltools(self, input_file: str, output_pdbqt: str) -> bool:
        """
        Prepare ligand using MGLTools
        """
        prepare_ligand = shutil.which('prepare_ligand4.py')
        if not prepare_ligand:
            return False
        
        try:
            cmd = ['python', prepare_ligand, '-l', input_file, '-o', output_pdbqt]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode == 0 and os.path.exists(output_pdbqt):
                self.logger.info("Ligand prepared successfully with MGLTools")
                return True
            else:
                self.logger.warning(f"MGLTools failed: {result.stderr}")
                return False
                
        except Exception as e:
            self.logger.warning(f"MGLTools preparation failed: {e}")
            return False
    
    def calculate_ligand_properties(self, ligand_file: str) -> Dict:
        """
        Calculate molecular properties of ligand
        
        Args:
            ligand_file: Path to ligand file
            
        Returns:
            Dictionary of molecular properties
        """
        properties = {}
        
        try:
            # Load molecule with RDKit
            if ligand_file.lower().endswith('.sdf'):
                mol = Chem.SDMolSupplier(ligand_file)[0]
            elif ligand_file.lower().endswith('.mol'):
                mol = Chem.MolFromMolFile(ligand_file)
            else:
                mol = Chem.MolFromMolFile(ligand_file)
            
            if mol is None:
                return properties
            
            # Calculate properties
            properties['molecular_weight'] = Descriptors.MolWt(mol)
            properties['logp'] = Descriptors.MolLogP(mol)
            properties['hbd'] = Descriptors.NumHDonors(mol)
            properties['hba'] = Descriptors.NumHAcceptors(mol)
            properties['rotatable_bonds'] = Descriptors.NumRotatableBonds(mol)
            properties['tpsa'] = Descriptors.TPSA(mol)
            properties['heavy_atoms'] = mol.GetNumHeavyAtoms()
            
            # Lipinski's Rule of Five
            properties['lipinski_violations'] = sum([
                properties['molecular_weight'] > 500,
                properties['logp'] > 5,
                properties['hbd'] > 5,
                properties['hba'] > 10
            ])
            
            properties['drug_like'] = properties['lipinski_violations'] <= 1
            
        except Exception as e:
            self.logger.error(f"Property calculation failed: {e}")
        
        return properties
    
    def get_ligand_dimensions(self, ligand_file: str) -> Tuple[float, float, float]:
        """
        Calculate ligand bounding box dimensions
        
        Args:
            ligand_file: Path to ligand file
            
        Returns:
            Tuple of (width, height, depth) in Angstroms
        """
        try:
            # Load molecule
            if ligand_file.lower().endswith('.sdf'):
                mol = Chem.SDMolSupplier(ligand_file)[0]
            elif ligand_file.lower().endswith('.mol'):
                mol = Chem.MolFromMolFile(ligand_file)
            else:
                mol = Chem.MolFromMolFile(ligand_file)
            
            if mol is None:
                return (10.0, 10.0, 10.0)  # Default dimensions
            
            # Get conformer
            if mol.GetNumConformers() == 0:
                AllChem.EmbedMolecule(mol)
            
            conf = mol.GetConformer()
            
            # Get atom coordinates
            coords = []
            for i in range(mol.GetNumAtoms()):
                pos = conf.GetAtomPosition(i)
                coords.append([pos.x, pos.y, pos.z])
            
            coords = np.array(coords)
            
            # Calculate bounding box
            min_coords = coords.min(axis=0)
            max_coords = coords.max(axis=0)
            dimensions = max_coords - min_coords
            
            return tuple(dimensions)
            
        except Exception as e:
            self.logger.error(f"Dimension calculation failed: {e}")
            return (10.0, 10.0, 10.0)  # Default dimensions
    
    def generate_conformers(self, ligand_file: str, output_dir: str, 
                          num_conformers: int = 10) -> List[str]:
        """
        Generate multiple conformers for flexible docking
        
        Args:
            ligand_file: Input ligand file
            output_dir: Directory to save conformers
            num_conformers: Number of conformers to generate
            
        Returns:
            List of paths to conformer files
        """
        conformer_files = []
        
        try:
            # Load molecule
            if ligand_file.lower().endswith('.sdf'):
                mol = Chem.SDMolSupplier(ligand_file)[0]
            elif ligand_file.lower().endswith('.mol'):
                mol = Chem.MolFromMolFile(ligand_file)
            else:
                mol = Chem.MolFromMolFile(ligand_file)
            
            if mol is None:
                return conformer_files
            
            # Add hydrogens
            mol = Chem.AddHs(mol)
            
            # Generate conformers
            conf_ids = AllChem.EmbedMultipleConfs(mol, numConfs=num_conformers, 
                                                randomSeed=42, clearConfs=True)
            
            # Optimize conformers
            for conf_id in conf_ids:
                AllChem.MMFFOptimizeMolecule(mol, confId=conf_id)
            
            # Save conformers
            os.makedirs(output_dir, exist_ok=True)
            
            for i, conf_id in enumerate(conf_ids):
                conformer_file = os.path.join(output_dir, f'conformer_{i+1}.sdf')
                
                writer = Chem.SDWriter(conformer_file)
                writer.write(mol, confId=conf_id)
                writer.close()
                
                conformer_files.append(conformer_file)
            
            self.logger.info(f"Generated {len(conformer_files)} conformers")
            
        except Exception as e:
            self.logger.error(f"Conformer generation failed: {e}")
        
        return conformer_files
    
    def validate_ligand_file(self, ligand_file: str) -> Tuple[bool, str]:
        """
        Validate ligand file format and content
        
        Args:
            ligand_file: Path to ligand file
            
        Returns:
            Tuple of (is_valid, error_message)
        """
        if not os.path.exists(ligand_file):
            return False, "File does not exist"
        
        try:
            # Try to load with RDKit
            if ligand_file.lower().endswith('.sdf'):
                mol = Chem.SDMolSupplier(ligand_file)[0]
            elif ligand_file.lower().endswith('.mol'):
                mol = Chem.MolFromMolFile(ligand_file)
            elif ligand_file.lower().endswith('.mol2'):
                mol = Chem.MolFromMol2File(ligand_file)
            else:
                mol = Chem.MolFromMolFile(ligand_file)
            
            if mol is None:
                return False, "Could not parse molecule"
            
            if mol.GetNumAtoms() == 0:
                return False, "No atoms found in molecule"
            
            if mol.GetNumHeavyAtoms() == 0:
                return False, "No heavy atoms found"
            
            return True, "Valid ligand file"
            
        except Exception as e:
            return False, f"Validation error: {str(e)}"
