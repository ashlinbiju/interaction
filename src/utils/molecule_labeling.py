"""
Molecule Labeling System
Labels drug and protein molecules with detailed annotations for visualization and analysis
"""

import numpy as np
from typing import Dict, List, Tuple, Optional
from Bio.PDB import PDBParser, PDBIO, Select
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
import logging


class MoleculeLabeler:
    """
    Comprehensive labeling system for drug and protein molecules
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
        self.pdb_parser = PDBParser(QUIET=True)
        
        # Amino acid properties
        self.aa_properties = {
            'ALA': {'type': 'nonpolar', 'charge': 0, 'size': 'small'},
            'VAL': {'type': 'nonpolar', 'charge': 0, 'size': 'medium'},
            'LEU': {'type': 'nonpolar', 'charge': 0, 'size': 'large'},
            'ILE': {'type': 'nonpolar', 'charge': 0, 'size': 'large'},
            'MET': {'type': 'nonpolar', 'charge': 0, 'size': 'large'},
            'PHE': {'type': 'aromatic', 'charge': 0, 'size': 'large'},
            'TYR': {'type': 'aromatic', 'charge': 0, 'size': 'large'},
            'TRP': {'type': 'aromatic', 'charge': 0, 'size': 'large'},
            'SER': {'type': 'polar', 'charge': 0, 'size': 'small'},
            'THR': {'type': 'polar', 'charge': 0, 'size': 'medium'},
            'CYS': {'type': 'polar', 'charge': 0, 'size': 'small'},
            'ASN': {'type': 'polar', 'charge': 0, 'size': 'medium'},
            'GLN': {'type': 'polar', 'charge': 0, 'size': 'large'},
            'ASP': {'type': 'acidic', 'charge': -1, 'size': 'medium'},
            'GLU': {'type': 'acidic', 'charge': -1, 'size': 'large'},
            'LYS': {'type': 'basic', 'charge': +1, 'size': 'large'},
            'ARG': {'type': 'basic', 'charge': +1, 'size': 'large'},
            'HIS': {'type': 'basic', 'charge': +0.5, 'size': 'large'},
            'PRO': {'type': 'nonpolar', 'charge': 0, 'size': 'medium'},
            'GLY': {'type': 'nonpolar', 'charge': 0, 'size': 'tiny'}
        }
    
    def label_protein(self, pdb_file: str, binding_site_residues: Optional[List] = None) -> Dict:
        """
        Label protein structure with comprehensive annotations
        
        Args:
            pdb_file: Path to PDB file
            binding_site_residues: List of residue IDs in binding site
            
        Returns:
            Dictionary with labeled protein information
        """
        try:
            structure = self.pdb_parser.get_structure('protein', pdb_file)
            
            labeled_protein = {
                'total_residues': 0,
                'total_atoms': 0,
                'chains': {},
                'residues': [],
                'binding_site_residues': [],
                'secondary_structure': {},
                'properties': {}
            }
            
            for model in structure:
                for chain in model:
                    chain_id = chain.get_id()
                    chain_info = {
                        'chain_id': chain_id,
                        'residues': [],
                        'n_residues': 0
                    }
                    
                    for residue in chain:
                        res_id = residue.get_id()[1]
                        res_name = residue.get_resname()
                        
                        # Skip water and other hetero atoms
                        if residue.get_id()[0] != ' ':
                            continue
                        
                        # Get residue properties
                        res_props = self.aa_properties.get(res_name, {
                            'type': 'unknown', 'charge': 0, 'size': 'unknown'
                        })
                        
                        # Extract atom information
                        atoms = []
                        for atom in residue:
                            atom_info = {
                                'name': atom.get_name(),
                                'element': atom.element if hasattr(atom, 'element') else 'X',
                                'coords': atom.get_coord().tolist(),
                                'bfactor': atom.get_bfactor(),
                                'occupancy': atom.get_occupancy()
                            }
                            atoms.append(atom_info)
                        
                        # Check if in binding site
                        is_binding_site = False
                        if binding_site_residues:
                            is_binding_site = res_id in binding_site_residues
                        
                        residue_info = {
                            'residue_id': res_id,
                            'residue_name': res_name,
                            'chain_id': chain_id,
                            'full_id': f"{chain_id}_{res_name}{res_id}",
                            'type': res_props['type'],
                            'charge': res_props['charge'],
                            'size': res_props['size'],
                            'is_binding_site': is_binding_site,
                            'n_atoms': len(atoms),
                            'atoms': atoms,
                            'center': np.mean([a['coords'] for a in atoms], axis=0).tolist()
                        }
                        
                        chain_info['residues'].append(residue_info)
                        labeled_protein['residues'].append(residue_info)
                        
                        if is_binding_site:
                            labeled_protein['binding_site_residues'].append(residue_info)
                        
                        labeled_protein['total_residues'] += 1
                        labeled_protein['total_atoms'] += len(atoms)
                    
                    chain_info['n_residues'] = len(chain_info['residues'])
                    labeled_protein['chains'][chain_id] = chain_info
            
            # Calculate protein properties
            labeled_protein['properties'] = self._calculate_protein_properties(labeled_protein)
            
            self.logger.info(f"Labeled protein with {labeled_protein['total_residues']} residues, "
                           f"{labeled_protein['total_atoms']} atoms")
            
            return labeled_protein
            
        except Exception as e:
            self.logger.error(f"Failed to label protein: {e}")
            return {}
    
    def label_ligand(self, ligand_file: str, format: str = 'sdf') -> Dict:
        """
        Label ligand molecule with comprehensive annotations
        
        Args:
            ligand_file: Path to ligand file
            format: File format ('sdf', 'mol2', 'pdb')
            
        Returns:
            Dictionary with labeled ligand information
        """
        try:
            # Read ligand
            if format == 'sdf':
                mol = Chem.SDMolSupplier(ligand_file)[0]
            elif format == 'mol2':
                mol = Chem.MolFromMol2File(ligand_file)
            elif format == 'pdb':
                mol = Chem.MolFromPDBFile(ligand_file)
            else:
                mol = Chem.MolFromMolFile(ligand_file)
            
            if mol is None:
                raise ValueError("Could not read ligand file")
            
            # Add hydrogens if not present
            mol = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, randomSeed=42)
            
            labeled_ligand = {
                'name': ligand_file.split('/')[-1].split('.')[0],
                'n_atoms': mol.GetNumAtoms(),
                'n_heavy_atoms': mol.GetNumHeavyAtoms(),
                'n_bonds': mol.GetNumBonds(),
                'atoms': [],
                'bonds': [],
                'functional_groups': [],
                'properties': {},
                'pharmacophore': {}
            }
            
            # Get 3D conformer
            conf = mol.GetConformer()
            
            # Label atoms
            for atom in mol.GetAtoms():
                atom_idx = atom.GetIdx()
                pos = conf.GetAtomPosition(atom_idx)
                
                atom_info = {
                    'index': atom_idx,
                    'element': atom.GetSymbol(),
                    'atomic_num': atom.GetAtomicNum(),
                    'coords': [pos.x, pos.y, pos.z],
                    'hybridization': str(atom.GetHybridization()),
                    'formal_charge': atom.GetFormalCharge(),
                    'is_aromatic': atom.GetIsAromatic(),
                    'is_in_ring': atom.IsInRing(),
                    'num_h': atom.GetTotalNumHs(),
                    'label': f"{atom.GetSymbol()}{atom_idx+1}"
                }
                
                labeled_ligand['atoms'].append(atom_info)
            
            # Label bonds
            for bond in mol.GetBonds():
                bond_info = {
                    'begin_atom': bond.GetBeginAtomIdx(),
                    'end_atom': bond.GetEndAtomIdx(),
                    'bond_type': str(bond.GetBondType()),
                    'is_aromatic': bond.GetIsAromatic(),
                    'is_conjugated': bond.GetIsConjugated(),
                    'is_in_ring': bond.IsInRing()
                }
                labeled_ligand['bonds'].append(bond_info)
            
            # Identify functional groups
            labeled_ligand['functional_groups'] = self._identify_functional_groups(mol)
            
            # Calculate molecular properties
            labeled_ligand['properties'] = self._calculate_ligand_properties(mol)
            
            # Identify pharmacophore features
            labeled_ligand['pharmacophore'] = self._identify_pharmacophore_features(mol)
            
            self.logger.info(f"Labeled ligand with {labeled_ligand['n_atoms']} atoms, "
                           f"{len(labeled_ligand['functional_groups'])} functional groups")
            
            return labeled_ligand
            
        except Exception as e:
            self.logger.error(f"Failed to label ligand: {e}")
            return {}
    
    def label_interactions(self, protein_labeled: Dict, ligand_labeled: Dict, 
                          docking_result: Dict) -> Dict:
        """
        Label protein-ligand interactions
        
        Args:
            protein_labeled: Labeled protein structure
            ligand_labeled: Labeled ligand structure
            docking_result: Docking results with pose information
            
        Returns:
            Dictionary with labeled interactions
        """
        interactions = {
            'hydrogen_bonds': [],
            'hydrophobic_contacts': [],
            'pi_stacking': [],
            'salt_bridges': [],
            'van_der_waals': [],
            'summary': {}
        }
        
        try:
            # Get best pose coordinates
            if 'poses' not in docking_result or not docking_result['poses']:
                return interactions
            
            best_pose = docking_result['poses'][0]
            ligand_atoms = best_pose['atoms']
            
            # Analyze interactions with binding site residues
            for residue in protein_labeled.get('binding_site_residues', []):
                for lig_atom in ligand_atoms:
                    lig_coord = np.array([lig_atom['x'], lig_atom['y'], lig_atom['z']])
                    
                    for prot_atom in residue['atoms']:
                        prot_coord = np.array(prot_atom['coords'])
                        distance = np.linalg.norm(lig_coord - prot_coord)
                        
                        # Hydrogen bonds (2.5 - 3.5 Å)
                        if 2.5 <= distance <= 3.5:
                            if self._can_form_hbond(lig_atom, prot_atom):
                                interactions['hydrogen_bonds'].append({
                                    'ligand_atom': lig_atom['name'],
                                    'protein_residue': residue['full_id'],
                                    'protein_atom': prot_atom['name'],
                                    'distance': float(distance),
                                    'type': 'H-bond'
                                })
                        
                        # Hydrophobic contacts (3.5 - 5.0 Å)
                        if 3.5 <= distance <= 5.0:
                            if self._is_hydrophobic_contact(residue, lig_atom, prot_atom):
                                interactions['hydrophobic_contacts'].append({
                                    'ligand_atom': lig_atom['name'],
                                    'protein_residue': residue['full_id'],
                                    'protein_atom': prot_atom['name'],
                                    'distance': float(distance),
                                    'type': 'Hydrophobic'
                                })
                        
                        # Van der Waals (general close contacts)
                        if 3.0 <= distance <= 4.5:
                            interactions['van_der_waals'].append({
                                'ligand_atom': lig_atom['name'],
                                'protein_residue': residue['full_id'],
                                'protein_atom': prot_atom['name'],
                                'distance': float(distance),
                                'type': 'VdW'
                            })
                
                # Check for salt bridges
                if residue['charge'] != 0:
                    salt_bridge = self._check_salt_bridge(residue, ligand_atoms)
                    if salt_bridge:
                        interactions['salt_bridges'].append(salt_bridge)
                
                # Check for pi-stacking
                if residue['type'] == 'aromatic':
                    pi_stack = self._check_pi_stacking(residue, ligand_atoms)
                    if pi_stack:
                        interactions['pi_stacking'].append(pi_stack)
            
            # Create summary
            interactions['summary'] = {
                'n_hydrogen_bonds': len(interactions['hydrogen_bonds']),
                'n_hydrophobic': len(interactions['hydrophobic_contacts']),
                'n_pi_stacking': len(interactions['pi_stacking']),
                'n_salt_bridges': len(interactions['salt_bridges']),
                'n_vdw': len(interactions['van_der_waals']),
                'total_interactions': sum([
                    len(interactions['hydrogen_bonds']),
                    len(interactions['hydrophobic_contacts']),
                    len(interactions['pi_stacking']),
                    len(interactions['salt_bridges'])
                ])
            }
            
            self.logger.info(f"Identified {interactions['summary']['total_interactions']} key interactions")
            
        except Exception as e:
            self.logger.error(f"Failed to label interactions: {e}")
        
        return interactions
    
    def _calculate_protein_properties(self, labeled_protein: Dict) -> Dict:
        """Calculate protein properties"""
        properties = {
            'total_mass': 0.0,
            'charge_distribution': {'positive': 0, 'negative': 0, 'neutral': 0},
            'residue_composition': {},
            'hydrophobic_percentage': 0.0
        }
        
        for residue in labeled_protein['residues']:
            res_name = residue['residue_name']
            properties['residue_composition'][res_name] = \
                properties['residue_composition'].get(res_name, 0) + 1
            
            if residue['charge'] > 0:
                properties['charge_distribution']['positive'] += 1
            elif residue['charge'] < 0:
                properties['charge_distribution']['negative'] += 1
            else:
                properties['charge_distribution']['neutral'] += 1
        
        return properties
    
    def _calculate_ligand_properties(self, mol) -> Dict:
        """Calculate ligand molecular properties"""
        return {
            'molecular_weight': Descriptors.MolWt(mol),
            'logP': Descriptors.MolLogP(mol),
            'hbd': Descriptors.NumHDonors(mol),
            'hba': Descriptors.NumHAcceptors(mol),
            'rotatable_bonds': Descriptors.NumRotatableBonds(mol),
            'tpsa': Descriptors.TPSA(mol),
            'n_rings': Descriptors.RingCount(mol),
            'n_aromatic_rings': Descriptors.NumAromaticRings(mol),
            'lipinski_violations': self._check_lipinski(mol)
        }
    
    def _identify_functional_groups(self, mol) -> List[Dict]:
        """Identify functional groups in molecule"""
        functional_groups = []
        
        # Define SMARTS patterns for common functional groups
        patterns = {
            'hydroxyl': '[OH]',
            'carboxyl': 'C(=O)[OH]',
            'amino': '[NH2]',
            'carbonyl': '[C]=[O]',
            'ester': 'C(=O)O',
            'ether': '[OD2]([#6])[#6]',
            'amide': 'C(=O)N',
            'sulfonyl': 'S(=O)(=O)',
            'nitro': '[N+](=O)[O-]',
            'halogen': '[F,Cl,Br,I]'
        }
        
        for name, smarts in patterns.items():
            pattern = Chem.MolFromSmarts(smarts)
            if pattern:
                matches = mol.GetSubstructMatches(pattern)
                if matches:
                    functional_groups.append({
                        'name': name,
                        'count': len(matches),
                        'atom_indices': [list(match) for match in matches]
                    })
        
        return functional_groups
    
    def _identify_pharmacophore_features(self, mol) -> Dict:
        """Identify pharmacophore features"""
        from rdkit.Chem import Lipinski
        
        return {
            'hbd_atoms': list(Lipinski._HDonors(mol)),
            'hba_atoms': list(Lipinski._HAcceptors(mol)),
            'aromatic_rings': mol.GetRingInfo().AtomRings(),
            'charged_atoms': [atom.GetIdx() for atom in mol.GetAtoms() 
                            if atom.GetFormalCharge() != 0]
        }
    
    def _check_lipinski(self, mol) -> int:
        """Check Lipinski's Rule of Five violations"""
        violations = 0
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        
        if mw > 500: violations += 1
        if logp > 5: violations += 1
        if hbd > 5: violations += 1
        if hba > 10: violations += 1
        
        return violations
    
    def _can_form_hbond(self, lig_atom: Dict, prot_atom: Dict) -> bool:
        """Check if atoms can form hydrogen bond"""
        donor_elements = ['N', 'O']
        acceptor_elements = ['N', 'O', 'S']
        
        lig_elem = lig_atom.get('element', '')
        prot_elem = prot_atom.get('element', '')
        
        return (lig_elem in donor_elements and prot_elem in acceptor_elements) or \
               (lig_elem in acceptor_elements and prot_elem in donor_elements)
    
    def _is_hydrophobic_contact(self, residue: Dict, lig_atom: Dict, prot_atom: Dict) -> bool:
        """Check if interaction is hydrophobic"""
        hydrophobic_residues = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO']
        hydrophobic_atoms = ['C']
        
        return (residue['residue_name'] in hydrophobic_residues and 
                lig_atom.get('element', '') in hydrophobic_atoms)
    
    def _check_salt_bridge(self, residue: Dict, ligand_atoms: List) -> Optional[Dict]:
        """Check for salt bridge formation"""
        # Simplified salt bridge detection
        if abs(residue['charge']) > 0:
            res_center = np.array(residue['center'])
            
            for lig_atom in ligand_atoms:
                lig_coord = np.array([lig_atom['x'], lig_atom['y'], lig_atom['z']])
                distance = np.linalg.norm(res_center - lig_coord)
                
                if distance < 4.0:  # Salt bridge distance threshold
                    return {
                        'residue': residue['full_id'],
                        'distance': float(distance),
                        'type': 'Salt Bridge'
                    }
        return None
    
    def _check_pi_stacking(self, residue: Dict, ligand_atoms: List) -> Optional[Dict]:
        """Check for pi-pi stacking"""
        # Simplified pi-stacking detection
        if residue['type'] == 'aromatic':
            res_center = np.array(residue['center'])
            
            # Check distance to ligand atoms
            min_dist = float('inf')
            for lig_atom in ligand_atoms:
                lig_coord = np.array([lig_atom['x'], lig_atom['y'], lig_atom['z']])
                distance = np.linalg.norm(res_center - lig_coord)
                min_dist = min(min_dist, distance)
            
            if min_dist < 5.0:  # Pi-stacking distance threshold
                return {
                    'residue': residue['full_id'],
                    'distance': float(min_dist),
                    'type': 'Pi-Stacking'
                }
        return None
    
    def generate_labeled_pdb(self, labeled_protein: Dict, output_file: str):
        """
        Generate PDB file with labels in remarks
        
        Args:
            labeled_protein: Labeled protein dictionary
            output_file: Output PDB file path
        """
        with open(output_file, 'w') as f:
            # Write header
            f.write("REMARK   1 LABELED PROTEIN STRUCTURE\n")
            f.write(f"REMARK   2 TOTAL RESIDUES: {labeled_protein['total_residues']}\n")
            f.write(f"REMARK   3 TOTAL ATOMS: {labeled_protein['total_atoms']}\n")
            f.write(f"REMARK   4 BINDING SITE RESIDUES: {len(labeled_protein['binding_site_residues'])}\n")
            
            # Write binding site information
            f.write("REMARK   5 BINDING SITE RESIDUES:\n")
            for res in labeled_protein['binding_site_residues']:
                f.write(f"REMARK   6 {res['full_id']} - {res['type']}\n")
            
        self.logger.info(f"Generated labeled PDB: {output_file}")
