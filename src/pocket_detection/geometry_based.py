"""
Geometry-based pocket detection algorithms
Advanced geometric methods for cavity detection
"""

import numpy as np
from typing import List, Dict, Tuple
from scipy.spatial import ConvexHull, Voronoi
from scipy.spatial.distance import cdist
from sklearn.cluster import DBSCAN
import logging

class GeometryBasedDetector:
    """
    Advanced geometry-based pocket detection using multiple algorithms
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def detect_pockets_alpha_spheres(self, atoms: np.ndarray, atom_radii: np.ndarray = None) -> List[Dict]:
        """
        Detect pockets using alpha sphere method
        
        Args:
            atoms: Array of atom coordinates
            atom_radii: Van der Waals radii for atoms
            
        Returns:
            List of detected pockets
        """
        if atom_radii is None:
            atom_radii = np.full(len(atoms), 1.7)  # Default radius
        
        # Generate alpha spheres
        alpha_spheres = self._generate_alpha_spheres(atoms, atom_radii)
        
        # Filter spheres that are in cavities
        cavity_spheres = self._filter_cavity_spheres(alpha_spheres, atoms, atom_radii)
        
        # Cluster spheres into pockets
        pockets = self._cluster_alpha_spheres(cavity_spheres, atoms)
        
        return pockets
    
    def _generate_alpha_spheres(self, atoms: np.ndarray, atom_radii: np.ndarray, 
                               alpha: float = 3.0) -> np.ndarray:
        """
        Generate alpha spheres for cavity detection
        """
        spheres = []
        
        # Use Voronoi diagram to find potential sphere centers
        try:
            vor = Voronoi(atoms)
            
            for vertex in vor.vertices:
                # Check if vertex is valid (not at infinity)
                if np.all(np.isfinite(vertex)):
                    # Calculate distance to nearest atoms
                    distances = cdist([vertex], atoms)[0]
                    min_dist = distances.min()
                    
                    # Check if sphere with radius alpha fits
                    if min_dist >= alpha:
                        spheres.append(vertex)
        
        except Exception as e:
            self.logger.warning(f"Voronoi diagram failed: {e}")
            # Fall back to grid-based approach
            return self._generate_grid_spheres(atoms, alpha)
        
        return np.array(spheres) if spheres else np.array([]).reshape(0, 3)
    
    def _generate_grid_spheres(self, atoms: np.ndarray, radius: float) -> np.ndarray:
        """
        Generate spheres on a regular grid as fallback
        """
        min_coords = atoms.min(axis=0) - 10.0
        max_coords = atoms.max(axis=0) + 10.0
        
        spacing = radius * 0.8
        x_range = np.arange(min_coords[0], max_coords[0], spacing)
        y_range = np.arange(min_coords[1], max_coords[1], spacing)
        z_range = np.arange(min_coords[2], max_coords[2], spacing)
        
        grid_points = np.array(np.meshgrid(x_range, y_range, z_range)).T.reshape(-1, 3)
        
        # Filter points that are far enough from atoms
        distances = cdist(grid_points, atoms)
        min_distances = distances.min(axis=1)
        
        valid_points = grid_points[min_distances >= radius]
        return valid_points
    
    def _filter_cavity_spheres(self, spheres: np.ndarray, atoms: np.ndarray, 
                              atom_radii: np.ndarray) -> np.ndarray:
        """
        Filter spheres that are actually in protein cavities
        """
        if len(spheres) == 0:
            return spheres
        
        cavity_spheres = []
        
        for sphere in spheres:
            # Check if sphere is buried (surrounded by protein atoms)
            distances = cdist([sphere], atoms)[0]
            
            # Count atoms within interaction distance
            nearby_atoms = np.sum(distances < 8.0)
            
            # Sphere should be surrounded but not overlapping
            min_distance = distances.min()
            if nearby_atoms >= 4 and min_distance > 1.4:  # Water probe radius
                cavity_spheres.append(sphere)
        
        return np.array(cavity_spheres) if cavity_spheres else np.array([]).reshape(0, 3)
    
    def _cluster_alpha_spheres(self, spheres: np.ndarray, atoms: np.ndarray) -> List[Dict]:
        """
        Cluster alpha spheres into distinct pockets
        """
        if len(spheres) == 0:
            return []
        
        # Cluster spheres
        clustering = DBSCAN(eps=4.0, min_samples=5).fit(spheres)
        labels = clustering.labels_
        
        pockets = []
        unique_labels = set(labels)
        
        for label in unique_labels:
            if label == -1:  # Noise
                continue
            
            cluster_spheres = spheres[labels == label]
            
            if len(cluster_spheres) < 5:
                continue
            
            # Calculate pocket properties
            center = cluster_spheres.mean(axis=0)
            
            # Estimate volume using convex hull
            try:
                hull = ConvexHull(cluster_spheres)
                volume = hull.volume
            except:
                volume = len(cluster_spheres) * 4.0  # Approximate
            
            # Calculate dimensions
            min_coords = cluster_spheres.min(axis=0)
            max_coords = cluster_spheres.max(axis=0)
            dimensions = max_coords - min_coords
            
            pocket = {
                'center': center.tolist(),
                'volume': volume,
                'dimensions': dimensions.tolist(),
                'min_coords': min_coords.tolist(),
                'max_coords': max_coords.tolist(),
                'n_spheres': len(cluster_spheres),
                'method': 'alpha_spheres'
            }
            
            pockets.append(pocket)
        
        return pockets
    
    def detect_pockets_convex_hull(self, atoms: np.ndarray) -> List[Dict]:
        """
        Detect pockets using convex hull analysis
        """
        try:
            # Create convex hull of protein atoms
            hull = ConvexHull(atoms)
            
            # Find points inside hull that are far from atoms (cavities)
            # Sample points within the hull
            min_coords = atoms.min(axis=0)
            max_coords = atoms.max(axis=0)
            
            # Generate sample points
            n_samples = 10000
            sample_points = np.random.uniform(min_coords, max_coords, (n_samples, 3))
            
            # Filter points inside convex hull
            inside_hull = self._points_inside_convex_hull(sample_points, hull)
            interior_points = sample_points[inside_hull]
            
            # Find cavity points (far from atoms)
            if len(interior_points) > 0:
                distances = cdist(interior_points, atoms)
                min_distances = distances.min(axis=1)
                
                cavity_points = interior_points[min_distances > 2.0]
                
                if len(cavity_points) > 0:
                    return self._cluster_cavity_points_simple(cavity_points)
            
        except Exception as e:
            self.logger.warning(f"Convex hull method failed: {e}")
        
        return []
    
    def _points_inside_convex_hull(self, points: np.ndarray, hull: ConvexHull) -> np.ndarray:
        """
        Check which points are inside the convex hull
        """
        # Use the equations of the hull facets
        inside = np.ones(len(points), dtype=bool)
        
        for equation in hull.equations:
            # equation: [a, b, c, d] represents ax + by + cz + d <= 0
            distances = np.dot(points, equation[:-1]) + equation[-1]
            inside &= distances <= 1e-12  # Small tolerance for numerical errors
        
        return inside
    
    def _cluster_cavity_points_simple(self, cavity_points: np.ndarray) -> List[Dict]:
        """
        Simple clustering of cavity points
        """
        if len(cavity_points) == 0:
            return []
        
        clustering = DBSCAN(eps=3.0, min_samples=20).fit(cavity_points)
        labels = clustering.labels_
        
        pockets = []
        unique_labels = set(labels)
        
        for label in unique_labels:
            if label == -1:
                continue
            
            cluster_points = cavity_points[labels == label]
            
            if len(cluster_points) < 50:
                continue
            
            center = cluster_points.mean(axis=0)
            volume = len(cluster_points) * 0.5  # Approximate
            
            min_coords = cluster_points.min(axis=0)
            max_coords = cluster_points.max(axis=0)
            dimensions = max_coords - min_coords
            
            pocket = {
                'center': center.tolist(),
                'volume': volume,
                'dimensions': dimensions.tolist(),
                'min_coords': min_coords.tolist(),
                'max_coords': max_coords.tolist(),
                'n_points': len(cluster_points),
                'method': 'convex_hull'
            }
            
            pockets.append(pocket)
        
        return pockets
