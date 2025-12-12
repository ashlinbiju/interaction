"""
Main Pocket Detection Interface
Provides unified interface for different pocket detection methods
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from Bio.PDB import PDBParser, Structure
from scipy.spatial.distance import cdist
from scipy.spatial import ConvexHull
import logging

class PocketDetector:
    """
    Main class for detecting binding pockets in protein structures
    """
    
    def __init__(self, method='geometry', fpocket_path=None):
        """
        Initialize pocket detector
        
        Args:
            method: Detection method ('geometry', 'fpocket', 'hybrid')
            fpocket_path: Path to fpocket executable (if using fpocket)
        """
        self.method = method
        self.fpocket_path = fpocket_path
        self.logger = logging.getLogger(__name__)
        
    def detect_pockets(self, pdb_file: str, min_volume: float = 200.0) -> List[Dict]:
        """
        Detect binding pockets in protein structure
        
        Args:
            pdb_file: Path to PDB file
            min_volume: Minimum pocket volume threshold
            
        Returns:
            List of pocket dictionaries with center, volume, and residues
        """
        if self.method == 'geometry':
            return self._geometry_based_detection(pdb_file, min_volume)
        elif self.method == 'fpocket':
            return self._fpocket_detection(pdb_file, min_volume)
        elif self.method == 'hybrid':
            return self._hybrid_detection(pdb_file, min_volume)
        else:
            raise ValueError(f"Unknown detection method: {self.method}")
    
    def _geometry_based_detection(self, pdb_file: str, min_volume: float) -> List[Dict]:
        """
        Geometry-based pocket detection using convex hull and cavity analysis
        """
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_file)
        
        # Extract atom coordinates
        atoms = []
        atom_info = []
        
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element != 'H':  # Skip hydrogens
                            atoms.append(atom.coord)
                            atom_info.append({
                                'chain': chain.id,
                                'residue': residue.get_resname(),
                                'residue_id': residue.id[1],
                                'atom': atom.name
                            })
        
        atoms = np.array(atoms)
        
        # Find potential pockets using grid-based approach
        pockets = self._find_cavities_grid_based(atoms, atom_info)
        
        # Filter by minimum volume
        filtered_pockets = [p for p in pockets if p['volume'] >= min_volume]
        
        # Sort by volume (largest first)
        filtered_pockets.sort(key=lambda x: x['volume'], reverse=True)
        
        return filtered_pockets
    
    def _find_cavities_grid_based(self, atoms: np.ndarray, atom_info: List[Dict]) -> List[Dict]:
        """
        Find cavities using 3D grid-based approach
        """
        # Define grid parameters
        grid_spacing = 1.0  # Angstrom
        probe_radius = 1.4  # Water probe radius
        
        # Calculate bounding box
        min_coords = atoms.min(axis=0) - 5.0
        max_coords = atoms.max(axis=0) + 5.0
        
        # Create 3D grid
        x_range = np.arange(min_coords[0], max_coords[0], grid_spacing)
        y_range = np.arange(min_coords[1], max_coords[1], grid_spacing)
        z_range = np.arange(min_coords[2], max_coords[2], grid_spacing)
        
        grid_points = np.array(np.meshgrid(x_range, y_range, z_range)).T.reshape(-1, 3)
        
        # Find grid points that are cavities (not too close to atoms)
        distances = cdist(grid_points, atoms)
        min_distances = distances.min(axis=1)
        
        # Points that are accessible to probe but not overlapping with atoms
        cavity_points = grid_points[(min_distances > probe_radius) & (min_distances < 8.0)]
        
        if len(cavity_points) == 0:
            return []
        
        # Cluster cavity points to identify distinct pockets
        pockets = self._cluster_cavity_points(cavity_points, atoms, atom_info)
        
        return pockets
    
    def _cluster_cavity_points(self, cavity_points: np.ndarray, atoms: np.ndarray, 
                              atom_info: List[Dict]) -> List[Dict]:
        """
        Cluster cavity points into distinct pockets
        """
        from sklearn.cluster import DBSCAN
        
        # Cluster cavity points
        clustering = DBSCAN(eps=3.0, min_samples=10).fit(cavity_points)
        labels = clustering.labels_
        
        pockets = []
        unique_labels = set(labels)
        
        for label in unique_labels:
            if label == -1:  # Noise points
                continue
                
            cluster_points = cavity_points[labels == label]
            
            if len(cluster_points) < 20:  # Skip very small clusters
                continue
            
            # Calculate pocket properties
            center = cluster_points.mean(axis=0)
            volume = len(cluster_points) * (1.0 ** 3)  # Approximate volume
            
            # Find nearby residues
            distances_to_atoms = cdist([center], atoms)[0]
            nearby_indices = np.where(distances_to_atoms < 6.0)[0]
            nearby_residues = list(set([
                f"{atom_info[i]['chain']}:{atom_info[i]['residue']}{atom_info[i]['residue_id']}"
                for i in nearby_indices
            ]))
            
            # Calculate pocket dimensions for grid box
            min_coords = cluster_points.min(axis=0)
            max_coords = cluster_points.max(axis=0)
            dimensions = max_coords - min_coords
            
            pocket = {
                'center': center.tolist(),
                'volume': volume,
                'residues': nearby_residues,
                'dimensions': dimensions.tolist(),
                'min_coords': min_coords.tolist(),
                'max_coords': max_coords.tolist(),
                'n_points': len(cluster_points)
            }
            
            pockets.append(pocket)
        
        return pockets
    
    def estimate_grid_box(self, pocket: Dict, padding: float = 5.0) -> Dict:
        """
        Estimate AutoDock Vina grid box parameters for a pocket
        
        Args:
            pocket: Pocket dictionary from detect_pockets
            padding: Additional padding around pocket (Angstrom)
            
        Returns:
            Dictionary with center_x, center_y, center_z, size_x, size_y, size_z
        """
        center = pocket['center']
        dimensions = pocket['dimensions']
        
        # Add padding to dimensions
        size_x = dimensions[0] + 2 * padding
        size_y = dimensions[1] + 2 * padding
        size_z = dimensions[2] + 2 * padding
        
        # Ensure minimum grid size
        min_size = 15.0
        size_x = max(size_x, min_size)
        size_y = max(size_y, min_size)
        size_z = max(size_z, min_size)
        
        # Ensure maximum grid size (Vina limitation)
        max_size = 30.0
        size_x = min(size_x, max_size)
        size_y = min(size_y, max_size)
        size_z = min(size_z, max_size)
        
        return {
            'center_x': center[0],
            'center_y': center[1],
            'center_z': center[2],
            'size_x': size_x,
            'size_y': size_y,
            'size_z': size_z
        }
    
    def _fpocket_detection(self, pdb_file: str, min_volume: float) -> List[Dict]:
        """
        Use fpocket for pocket detection (if available)
        """
        # This would integrate with fpocket if installed
        # For now, fall back to geometry-based method
        self.logger.warning("fpocket not implemented, falling back to geometry-based detection")
        return self._geometry_based_detection(pdb_file, min_volume)
    
    def _hybrid_detection(self, pdb_file: str, min_volume: float) -> List[Dict]:
        """
        Combine multiple detection methods
        """
        geometry_pockets = self._geometry_based_detection(pdb_file, min_volume)
        # Could combine with fpocket results here
        return geometry_pockets
