"""
Validation Utilities
Validation functions for protein and ligand files
"""

import os
from typing import Tuple, List, Dict
from Bio.PDB import PDBParser
from rdkit import Chem
import logging

class ValidationUtils:
    """
    Utility class for validating molecular files and data
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def validate_protein_file(self, protein_file: str) -> Tuple[bool, str]:
        """
        Validate protein PDB file
        
        Args:
            protein_file: Path to protein file
            
        Returns:
            Tuple of (is_valid, error_message)
        """
        if not os.path.exists(protein_file):
            return False, "File does not exist"
        
        if not protein_file.lower().endswith('.pdb'):
            return False, "File must be in PDB format"
        
        try:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure('protein', protein_file)
            
            # Check if structure has atoms
            atom_count = 0
            for model in structure:
                for chain in model:
                    for residue in chain:
                        for atom in residue:
                            atom_count += 1
                            if atom_count > 10:  # Found enough atoms
                                break
                        if atom_count > 10:
                            break
                    if atom_count > 10:
                        break
                if atom_count > 10:
                    break
            
            if atom_count == 0:
                return False, "No atoms found in PDB file"
            
            return True, "Valid PDB file"
            
        except Exception as e:
            return False, f"PDB parsing error: {str(e)}"
    
    def validate_ligand_file(self, ligand_file: str) -> Tuple[bool, str]:
        """
        Validate ligand file
        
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
            return False, f"Ligand validation error: {str(e)}"
    
    def validate_docking_parameters(self, grid_box: Dict) -> Tuple[bool, List[str]]:
        """
        Validate AutoDock Vina grid box parameters
        
        Args:
            grid_box: Grid box parameters dictionary
            
        Returns:
            Tuple of (is_valid, list_of_issues)
        """
        issues = []
        
        # Check required parameters
        required_params = ['center_x', 'center_y', 'center_z', 'size_x', 'size_y', 'size_z']
        for param in required_params:
            if param not in grid_box:
                issues.append(f"Missing required parameter: {param}")
        
        if issues:
            return False, issues
        
        # Check parameter ranges
        for coord in ['center_x', 'center_y', 'center_z']:
            value = grid_box[coord]
            if not isinstance(value, (int, float)):
                issues.append(f"{coord} must be a number")
            elif abs(value) > 1000:
                issues.append(f"{coord} value seems unreasonable: {value}")
        
        for size in ['size_x', 'size_y', 'size_z']:
            value = grid_box[size]
            if not isinstance(value, (int, float)):
                issues.append(f"{size} must be a number")
            elif value <= 0:
                issues.append(f"{size} must be positive: {value}")
            elif value > 50:
                issues.append(f"{size} is too large (max 50): {value}")
            elif value < 10:
                issues.append(f"{size} is too small (min 10): {value}")
        
        return len(issues) == 0, issues
    
    def validate_pocket_data(self, pocket: Dict) -> Tuple[bool, List[str]]:
        """
        Validate pocket data structure
        
        Args:
            pocket: Pocket dictionary
            
        Returns:
            Tuple of (is_valid, list_of_issues)
        """
        issues = []
        
        # Check required fields
        required_fields = ['center', 'volume', 'dimensions']
        for field in required_fields:
            if field not in pocket:
                issues.append(f"Missing required field: {field}")
        
        if issues:
            return False, issues
        
        # Validate center coordinates
        center = pocket.get('center', [])
        if not isinstance(center, list) or len(center) != 3:
            issues.append("Center must be a list of 3 coordinates")
        else:
            for i, coord in enumerate(center):
                if not isinstance(coord, (int, float)):
                    issues.append(f"Center coordinate {i} must be a number")
        
        # Validate volume
        volume = pocket.get('volume', 0)
        if not isinstance(volume, (int, float)):
            issues.append("Volume must be a number")
        elif volume <= 0:
            issues.append("Volume must be positive")
        
        # Validate dimensions
        dimensions = pocket.get('dimensions', [])
        if not isinstance(dimensions, list) or len(dimensions) != 3:
            issues.append("Dimensions must be a list of 3 values")
        else:
            for i, dim in enumerate(dimensions):
                if not isinstance(dim, (int, float)):
                    issues.append(f"Dimension {i} must be a number")
                elif dim <= 0:
                    issues.append(f"Dimension {i} must be positive")
        
        return len(issues) == 0, issues
    
    def check_software_dependencies(self) -> Dict[str, bool]:
        """
        Check availability of required software
        
        Returns:
            Dictionary of software availability
        """
        dependencies = {}
        
        # Check AutoDock Vina
        try:
            import subprocess
            result = subprocess.run(['vina', '--help'], capture_output=True, timeout=5)
            dependencies['vina'] = result.returncode == 0
        except:
            dependencies['vina'] = False
        
        # Check PyMOL
        try:
            import pymol
            dependencies['pymol'] = True
        except ImportError:
            dependencies['pymol'] = False
        
        # Check RDKit
        try:
            from rdkit import Chem
            dependencies['rdkit'] = True
        except ImportError:
            dependencies['rdkit'] = False
        
        # Check BioPython
        try:
            from Bio.PDB import PDBParser
            dependencies['biopython'] = True
        except ImportError:
            dependencies['biopython'] = False
        
        # Check Open Babel
        try:
            result = subprocess.run(['obabel', '--help'], capture_output=True, timeout=5)
            dependencies['openbabel'] = result.returncode == 0
        except:
            dependencies['openbabel'] = False
        
        return dependencies
