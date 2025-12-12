import numpy as np
from collections import defaultdict

class PDBParser:
    """
    A simple parser for PDB files to extract protein, ligand, and pocket information.
    """
    def __init__(self, pdb_path):
        self.pdb_path = pdb_path
        self.lines = self._read_pdb()
        self.protein_atoms = self._get_atoms('ATOM')
        self.hetatms = self._get_atoms('HETATM')

    def _read_pdb(self):
        with open(self.pdb_path, 'r') as f:
            return f.readlines()

    def _get_atoms(self, record_type):
        return [line for line in self.lines if line.startswith(record_type)]

    def extract_ligand(self, ligand_name):
        """Extracts coordinates of a ligand with a specific residue name."""
        ligand_coords = []
        for line in self.hetatms:
            if line[17:20].strip() == ligand_name:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                ligand_coords.append([x, y, z])
        return ligand_coords

    def find_ligand_residue_name(self):
        """Finds the most likely ligand by identifying the largest non-standard residue."""
        residue_counts = defaultdict(int)
        # Exclude water and common ions
        excluded_residues = ['HOH']

        for line in self.hetatms:
            res_name = line[17:20].strip()
            if res_name not in excluded_residues:
                residue_counts[res_name] += 1
        
        if not residue_counts:
            return None

        # Return the residue name with the highest atom count
        return max(residue_counts, key=residue_counts.get)
