"""
Data Processing Utilities
Utilities for processing molecular data and results
"""

import numpy as np
import pandas as pd
from typing import List, Dict, Tuple, Optional
import json
import logging

class DataProcessor:
    """
    Utility class for processing molecular data
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def process_docking_results(self, results: List[Dict]) -> pd.DataFrame:
        """
        Process docking results into a pandas DataFrame
        
        Args:
            results: List of docking result dictionaries
            
        Returns:
            DataFrame with processed results
        """
        processed_data = []
        
        for result in results:
            if not result.get('success', False):
                continue
            
            pocket_id = result.get('pocket_id', 'N/A')
            best_affinity = result.get('best_affinity', 0.0)
            binding_modes = result.get('binding_modes', [])
            pocket_info = result.get('pocket_info', {})
            
            row = {
                'pocket_id': pocket_id,
                'best_affinity': best_affinity,
                'num_binding_modes': len(binding_modes),
                'pocket_volume': pocket_info.get('volume', 0.0),
                'pocket_center_x': pocket_info.get('center', [0, 0, 0])[0],
                'pocket_center_y': pocket_info.get('center', [0, 0, 0])[1],
                'pocket_center_z': pocket_info.get('center', [0, 0, 0])[2],
                'success': True
            }
            
            # Add binding mode details
            if binding_modes:
                for i, mode in enumerate(binding_modes[:3]):  # Top 3 modes
                    row[f'mode_{i+1}_affinity'] = mode.get('affinity', 0.0)
                    row[f'mode_{i+1}_rmsd_lb'] = mode.get('rmsd_lb', 0.0)
                    row[f'mode_{i+1}_rmsd_ub'] = mode.get('rmsd_ub', 0.0)
            
            processed_data.append(row)
        
        return pd.DataFrame(processed_data)
    
    def calculate_pocket_statistics(self, pockets: List[Dict]) -> Dict:
        """
        Calculate statistics for detected pockets
        
        Args:
            pockets: List of pocket dictionaries
            
        Returns:
            Statistics dictionary
        """
        if not pockets:
            return {}
        
        volumes = [p.get('volume', 0) for p in pockets]
        n_points = [p.get('n_points', 0) for p in pockets]
        n_residues = [len(p.get('residues', [])) for p in pockets]
        
        stats = {
            'total_pockets': len(pockets),
            'volume_stats': {
                'mean': np.mean(volumes),
                'std': np.std(volumes),
                'min': np.min(volumes),
                'max': np.max(volumes),
                'median': np.median(volumes)
            },
            'points_stats': {
                'mean': np.mean(n_points),
                'std': np.std(n_points),
                'min': np.min(n_points),
                'max': np.max(n_points)
            },
            'residues_stats': {
                'mean': np.mean(n_residues),
                'std': np.std(n_residues),
                'min': np.min(n_residues),
                'max': np.max(n_residues)
            }
        }
        
        return stats
    
    def rank_pockets_by_druggability(self, pockets: List[Dict]) -> List[Dict]:
        """
        Rank pockets by druggability score
        
        Args:
            pockets: List of pocket dictionaries
            
        Returns:
            Ranked list of pockets with druggability scores
        """
        scored_pockets = []
        
        for pocket in pockets:
            score = self._calculate_druggability_score(pocket)
            pocket_copy = pocket.copy()
            pocket_copy['druggability_score'] = score
            scored_pockets.append(pocket_copy)
        
        # Sort by score (highest first)
        scored_pockets.sort(key=lambda x: x['druggability_score'], reverse=True)
        
        return scored_pockets
    
    def _calculate_druggability_score(self, pocket: Dict) -> float:
        """
        Calculate druggability score for a pocket
        
        Args:
            pocket: Pocket dictionary
            
        Returns:
            Druggability score (0-1)
        """
        volume = pocket.get('volume', 0)
        n_points = pocket.get('n_points', 0)
        n_residues = len(pocket.get('residues', []))
        dimensions = pocket.get('dimensions', [0, 0, 0])
        
        # Volume score (optimal range: 300-1500 Ų)
        if 300 <= volume <= 1500:
            volume_score = 1.0
        elif volume < 300:
            volume_score = volume / 300.0
        else:
            volume_score = max(0.1, 1500.0 / volume)
        
        # Shape score (prefer more spherical pockets)
        if max(dimensions) > 0:
            shape_score = min(dimensions) / max(dimensions)
        else:
            shape_score = 0.0
        
        # Complexity score (based on number of cavity points)
        complexity_score = min(1.0, n_points / 200.0)
        
        # Residue diversity score
        residue_score = min(1.0, n_residues / 15.0)
        
        # Weighted combination
        total_score = (
            volume_score * 0.4 +
            shape_score * 0.2 +
            complexity_score * 0.2 +
            residue_score * 0.2
        )
        
        return min(1.0, max(0.0, total_score))
    
    def export_results_to_json(self, results: Dict, output_file: str) -> bool:
        """
        Export results to JSON file
        
        Args:
            results: Results dictionary
            output_file: Output JSON file path
            
        Returns:
            Success status
        """
        try:
            # Convert numpy arrays to lists for JSON serialization
            json_results = self._convert_for_json(results)
            
            with open(output_file, 'w') as f:
                json.dump(json_results, f, indent=2)
            
            self.logger.info(f"Results exported to JSON: {output_file}")
            return True
            
        except Exception as e:
            self.logger.error(f"JSON export failed: {e}")
            return False
    
    def _convert_for_json(self, obj):
        """
        Convert object for JSON serialization
        """
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        elif isinstance(obj, np.integer):
            return int(obj)
        elif isinstance(obj, np.floating):
            return float(obj)
        elif isinstance(obj, dict):
            return {key: self._convert_for_json(value) for key, value in obj.items()}
        elif isinstance(obj, list):
            return [self._convert_for_json(item) for item in obj]
        else:
            return obj
    
    def create_summary_statistics(self, results: Dict) -> Dict:
        """
        Create summary statistics from complete results
        
        Args:
            results: Complete results dictionary
            
        Returns:
            Summary statistics
        """
        summary = {
            'timestamp': pd.Timestamp.now().isoformat(),
            'protein_file': results.get('protein_file', ''),
            'ligand_file': results.get('ligand_file', ''),
        }
        
        # Pocket statistics
        pockets = results.get('detected_pockets', [])
        if pockets:
            pocket_stats = self.calculate_pocket_statistics(pockets)
            summary['pocket_statistics'] = pocket_stats
        
        # Docking statistics
        docking_results = results.get('docking_results', [])
        successful_dockings = [r for r in docking_results if r.get('success', False)]
        
        if successful_dockings:
            affinities = [r.get('best_affinity', 0) for r in successful_dockings]
            summary['docking_statistics'] = {
                'total_attempts': len(docking_results),
                'successful_dockings': len(successful_dockings),
                'success_rate': len(successful_dockings) / len(docking_results),
                'best_affinity': min(affinities),
                'worst_affinity': max(affinities),
                'mean_affinity': np.mean(affinities),
                'std_affinity': np.std(affinities)
            }
        
        # Analysis summary
        analysis = results.get('analysis', {})
        if analysis:
            summary['analysis_summary'] = {
                'recommended_pocket': analysis.get('recommended_pocket'),
                'best_affinity': analysis.get('best_affinity'),
                'binding_strength': self._classify_binding_strength(analysis.get('best_affinity', 0)),
                'drug_likeness': analysis.get('ligand_properties', {}).get('drug_like', False),
                'recommendations_count': len(analysis.get('recommendations', []))
            }
        
        return summary
    
    def _classify_binding_strength(self, affinity: float) -> str:
        """
        Classify binding strength based on affinity
        
        Args:
            affinity: Binding affinity in kcal/mol
            
        Returns:
            Binding strength classification
        """
        if affinity < -9.0:
            return 'Very Strong'
        elif affinity < -7.0:
            return 'Strong'
        elif affinity < -5.0:
            return 'Moderate'
        elif affinity < -3.0:
            return 'Weak'
        else:
            return 'Very Weak'
    
    def filter_results_by_criteria(self, results: List[Dict], 
                                 min_affinity: float = -5.0,
                                 min_pocket_volume: float = 200.0) -> List[Dict]:
        """
        Filter docking results by specified criteria
        
        Args:
            results: List of docking results
            min_affinity: Minimum binding affinity threshold
            min_pocket_volume: Minimum pocket volume threshold
            
        Returns:
            Filtered results
        """
        filtered = []
        
        for result in results:
            if not result.get('success', False):
                continue
            
            affinity = result.get('best_affinity', 0)
            pocket_info = result.get('pocket_info', {})
            volume = pocket_info.get('volume', 0)
            
            if affinity <= min_affinity and volume >= min_pocket_volume:
                filtered.append(result)
        
        return filtered
