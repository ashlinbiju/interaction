"""
Grid Box Estimation for AutoDock Vina
Intelligent estimation of grid box parameters from pocket information
"""

import numpy as np
from typing import Dict, List, Tuple, Optional
import logging

class GridBoxEstimator:
    """
    Estimates optimal grid box parameters for AutoDock Vina based on pocket information
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
        
        # Default parameters
        self.min_box_size = 15.0  # Minimum grid box size (Angstrom)
        self.max_box_size = 30.0  # Maximum grid box size (Vina limitation)
        self.default_padding = 5.0  # Default padding around pocket
        
    def estimate_from_pocket(self, pocket: Dict, padding: Optional[float] = None) -> Dict:
        """
        Estimate grid box parameters from pocket information
        
        Args:
            pocket: Pocket dictionary with center, dimensions, etc.
            padding: Additional padding around pocket (default: 5.0 Angstrom)
            
        Returns:
            Dictionary with Vina grid box parameters
        """
        if padding is None:
            padding = self.default_padding
        
        center = pocket.get('center', [0.0, 0.0, 0.0])
        dimensions = pocket.get('dimensions', [15.0, 15.0, 15.0])
        
        # Calculate grid box size with padding
        size_x = max(dimensions[0] + 2 * padding, self.min_box_size)
        size_y = max(dimensions[1] + 2 * padding, self.min_box_size)
        size_z = max(dimensions[2] + 2 * padding, self.min_box_size)
        
        # Ensure we don't exceed Vina's maximum box size
        size_x = min(size_x, self.max_box_size)
        size_y = min(size_y, self.max_box_size)
        size_z = min(size_z, self.max_box_size)
        
        grid_box = {
            'center_x': float(center[0]),
            'center_y': float(center[1]),
            'center_z': float(center[2]),
            'size_x': float(size_x),
            'size_y': float(size_y),
            'size_z': float(size_z)
        }
        
        self.logger.info(f"Estimated grid box: center=({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}), "
                        f"size=({size_x:.2f}, {size_y:.2f}, {size_z:.2f})")
        
        return grid_box
    
    def estimate_from_ligand_position(self, ligand_coords: np.ndarray, 
                                    padding: Optional[float] = None) -> Dict:
        """
        Estimate grid box from known ligand coordinates (for redocking)
        
        Args:
            ligand_coords: Array of ligand atom coordinates
            padding: Padding around ligand
            
        Returns:
            Grid box parameters
        """
        if padding is None:
            padding = self.default_padding
        
        # Calculate bounding box of ligand
        min_coords = ligand_coords.min(axis=0)
        max_coords = ligand_coords.max(axis=0)
        
        # Calculate center and dimensions
        center = (min_coords + max_coords) / 2
        dimensions = max_coords - min_coords
        
        # Create pocket-like dictionary
        pocket = {
            'center': center.tolist(),
            'dimensions': dimensions.tolist()
        }
        
        return self.estimate_from_pocket(pocket, padding)
    
    def estimate_multiple_conformations(self, pockets: List[Dict], 
                                      ligand_flexibility: float = 2.0) -> List[Dict]:
        """
        Estimate grid boxes for multiple pockets with ligand flexibility consideration
        
        Args:
            pockets: List of pocket dictionaries
            ligand_flexibility: Factor to account for ligand flexibility
            
        Returns:
            List of grid box parameters
        """
        grid_boxes = []
        
        for pocket in pockets:
            # Increase padding for ligand flexibility
            flexible_padding = self.default_padding * ligand_flexibility
            grid_box = self.estimate_from_pocket(pocket, flexible_padding)
            
            # Add pocket ranking information
            grid_box['pocket_volume'] = pocket.get('volume', 0.0)
            grid_box['pocket_score'] = self._calculate_pocket_score(pocket)
            
            grid_boxes.append(grid_box)
        
        # Sort by pocket score (best first)
        grid_boxes.sort(key=lambda x: x['pocket_score'], reverse=True)
        
        return grid_boxes
    
    def _calculate_pocket_score(self, pocket: Dict) -> float:
        """
        Calculate a score for pocket druggability/attractiveness
        """
        volume = pocket.get('volume', 0.0)
        n_points = pocket.get('n_points', 0)
        n_residues = len(pocket.get('residues', []))
        
        # Simple scoring function
        # Larger volume, more cavity points, and more surrounding residues = better
        volume_score = min(volume / 1000.0, 1.0)  # Normalize volume
        points_score = min(n_points / 100.0, 1.0)  # Normalize points
        residue_score = min(n_residues / 20.0, 1.0)  # Normalize residues
        
        total_score = (volume_score * 0.4 + points_score * 0.3 + residue_score * 0.3)
        
        return total_score
    
    def optimize_grid_box_for_ligand(self, grid_box: Dict, ligand_size: Tuple[float, float, float]) -> Dict:
        """
        Optimize grid box size based on ligand dimensions
        
        Args:
            grid_box: Initial grid box parameters
            ligand_size: Ligand dimensions (x, y, z)
            
        Returns:
            Optimized grid box parameters
        """
        optimized = grid_box.copy()
        
        # Ensure grid box is large enough for the ligand
        min_required_x = ligand_size[0] + 10.0  # 5A padding on each side
        min_required_y = ligand_size[1] + 10.0
        min_required_z = ligand_size[2] + 10.0
        
        optimized['size_x'] = max(optimized['size_x'], min_required_x)
        optimized['size_y'] = max(optimized['size_y'], min_required_y)
        optimized['size_z'] = max(optimized['size_z'], min_required_z)
        
        # Still respect maximum limits
        optimized['size_x'] = min(optimized['size_x'], self.max_box_size)
        optimized['size_y'] = min(optimized['size_y'], self.max_box_size)
        optimized['size_z'] = min(optimized['size_z'], self.max_box_size)
        
        return optimized
    
    def validate_grid_box(self, grid_box: Dict) -> Tuple[bool, List[str]]:
        """
        Validate grid box parameters for Vina compatibility
        
        Args:
            grid_box: Grid box parameters
            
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
        
        # Check size limits
        for dim in ['size_x', 'size_y', 'size_z']:
            size = grid_box[dim]
            if size < self.min_box_size:
                issues.append(f"{dim} ({size:.2f}) is below minimum ({self.min_box_size})")
            if size > self.max_box_size:
                issues.append(f"{dim} ({size:.2f}) exceeds maximum ({self.max_box_size})")
        
        # Check for reasonable center coordinates
        for coord in ['center_x', 'center_y', 'center_z']:
            value = grid_box[coord]
            if abs(value) > 1000.0:  # Sanity check
                issues.append(f"{coord} ({value:.2f}) seems unreasonable")
        
        return len(issues) == 0, issues
    
    def create_vina_config_file(self, grid_box: Dict, receptor_file: str, 
                               ligand_file: str, output_file: str, 
                               config_path: str) -> str:
        """
        Create AutoDock Vina configuration file
        
        Args:
            grid_box: Grid box parameters
            receptor_file: Path to receptor PDBQT file
            ligand_file: Path to ligand PDBQT file
            output_file: Path for output PDBQT file
            config_path: Path where to save config file
            
        Returns:
            Path to created config file
        """
        config_content = f"""# AutoDock Vina configuration file
# Generated automatically by DrugProteinDocking

receptor = {receptor_file}
ligand = {ligand_file}
out = {output_file}

center_x = {grid_box['center_x']:.3f}
center_y = {grid_box['center_y']:.3f}
center_z = {grid_box['center_z']:.3f}

size_x = {grid_box['size_x']:.3f}
size_y = {grid_box['size_y']:.3f}
size_z = {grid_box['size_z']:.3f}

exhaustiveness = 8
num_modes = 9
energy_range = 3
"""
        
        try:
            with open(config_path, 'w') as f:
                f.write(config_content)
            
            self.logger.info(f"Created Vina config file: {config_path}")
            return config_path
            
        except Exception as e:
            self.logger.error(f"Failed to create config file: {e}")
            raise
    
    def estimate_from_binding_site_residues(self, residue_coords: List[np.ndarray], 
                                          padding: Optional[float] = None) -> Dict:
        """
        Estimate grid box from binding site residue coordinates
        
        Args:
            residue_coords: List of coordinate arrays for binding site residues
            padding: Padding around binding site
            
        Returns:
            Grid box parameters
        """
        if not residue_coords:
            raise ValueError("No residue coordinates provided")
        
        if padding is None:
            padding = self.default_padding
        
        # Combine all residue coordinates
        all_coords = np.vstack(residue_coords)
        
        # Calculate bounding box
        min_coords = all_coords.min(axis=0)
        max_coords = all_coords.max(axis=0)
        
        # Calculate center and dimensions
        center = (min_coords + max_coords) / 2
        dimensions = max_coords - min_coords
        
        # Create pocket-like dictionary
        pocket = {
            'center': center.tolist(),
            'dimensions': dimensions.tolist()
        }
        
        return self.estimate_from_pocket(pocket, padding)
