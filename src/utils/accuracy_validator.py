"""
Accuracy Validation and Metrics System
Comprehensive validation of docking results and prediction accuracy
"""

import numpy as np
from typing import Dict, List, Tuple, Optional
from scipy.spatial.distance import cdist
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
import logging
import json


class AccuracyValidator:
    """
    Validates accuracy of docking predictions and grid box estimations
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
        
        # Thresholds for validation
        self.rmsd_excellent = 2.0  # Angstrom
        self.rmsd_good = 3.0
        self.rmsd_acceptable = 5.0
        
        self.affinity_error_excellent = 1.0  # kcal/mol
        self.affinity_error_good = 2.0
        
    def validate_docking_accuracy(self, predicted_result: Dict, 
                                  reference_result: Optional[Dict] = None) -> Dict:
        """
        Validate docking accuracy with comprehensive metrics
        
        Args:
            predicted_result: Predicted docking results
            reference_result: Reference/known results (if available)
            
        Returns:
            Dictionary with accuracy metrics
        """
        metrics = {
            'overall_quality': 'unknown',
            'binding_affinity': {},
            'pose_quality': {},
            'grid_box_quality': {},
            'confidence_score': 0.0,
            'validation_details': {}
        }
        
        try:
            # Validate binding affinity
            if 'best_affinity' in predicted_result:
                metrics['binding_affinity'] = self._validate_binding_affinity(
                    predicted_result['best_affinity'],
                    reference_result.get('best_affinity') if reference_result else None
                )
            
            # Validate pose quality
            if 'poses' in predicted_result:
                metrics['pose_quality'] = self._validate_pose_quality(
                    predicted_result['poses'],
                    reference_result.get('poses') if reference_result else None
                )
            
            # Validate grid box
            if 'grid_box' in predicted_result:
                metrics['grid_box_quality'] = self._validate_grid_box(
                    predicted_result['grid_box'],
                    reference_result.get('grid_box') if reference_result else None
                )
            
            # Calculate overall confidence score
            metrics['confidence_score'] = self._calculate_confidence_score(metrics)
            
            # Determine overall quality
            metrics['overall_quality'] = self._determine_quality_rating(metrics)
            
            self.logger.info(f"Validation complete. Quality: {metrics['overall_quality']}, "
                           f"Confidence: {metrics['confidence_score']:.2f}")
            
        except Exception as e:
            self.logger.error(f"Validation failed: {e}")
            metrics['error'] = str(e)
        
        return metrics
    
    def _validate_binding_affinity(self, predicted_affinity: float, 
                                   reference_affinity: Optional[float] = None) -> Dict:
        """Validate binding affinity predictions"""
        validation = {
            'predicted_value': predicted_affinity,
            'quality': 'unknown',
            'reliability_score': 0.0
        }
        
        # Check if value is in reasonable range
        if -20.0 <= predicted_affinity <= -2.0:
            validation['in_reasonable_range'] = True
            validation['reliability_score'] += 0.5
        else:
            validation['in_reasonable_range'] = False
            validation['warning'] = f"Affinity {predicted_affinity:.2f} outside typical range"
        
        # Classify binding strength
        if predicted_affinity < -10.0:
            validation['strength'] = 'Very Strong'
            validation['reliability_score'] += 0.3
        elif predicted_affinity < -7.0:
            validation['strength'] = 'Strong'
            validation['reliability_score'] += 0.4
        elif predicted_affinity < -5.0:
            validation['strength'] = 'Moderate'
            validation['reliability_score'] += 0.3
        else:
            validation['strength'] = 'Weak'
            validation['reliability_score'] += 0.2
        
        # Compare with reference if available
        if reference_affinity is not None:
            validation['reference_value'] = reference_affinity
            error = abs(predicted_affinity - reference_affinity)
            validation['absolute_error'] = error
            validation['relative_error'] = (error / abs(reference_affinity)) * 100
            
            if error < self.affinity_error_excellent:
                validation['quality'] = 'Excellent'
                validation['reliability_score'] = 1.0
            elif error < self.affinity_error_good:
                validation['quality'] = 'Good'
                validation['reliability_score'] = 0.8
            else:
                validation['quality'] = 'Acceptable'
                validation['reliability_score'] = 0.6
        else:
            validation['quality'] = 'Estimated'
        
        return validation
    
    def _validate_pose_quality(self, predicted_poses: List[Dict], 
                               reference_poses: Optional[List[Dict]] = None) -> Dict:
        """Validate predicted binding poses"""
        validation = {
            'n_poses': len(predicted_poses),
            'quality': 'unknown',
            'rmsd_metrics': {},
            'clustering_score': 0.0
        }
        
        if not predicted_poses:
            validation['quality'] = 'Failed'
            return validation
        
        # Analyze pose diversity
        if len(predicted_poses) > 1:
            validation['clustering_score'] = self._calculate_pose_clustering(predicted_poses)
        
        # Compare with reference poses if available
        if reference_poses:
            rmsd_values = self._calculate_rmsd_to_reference(predicted_poses, reference_poses)
            validation['rmsd_metrics'] = {
                'min_rmsd': float(np.min(rmsd_values)),
                'mean_rmsd': float(np.mean(rmsd_values)),
                'max_rmsd': float(np.max(rmsd_values)),
                'rmsd_values': rmsd_values.tolist()
            }
            
            min_rmsd = validation['rmsd_metrics']['min_rmsd']
            if min_rmsd < self.rmsd_excellent:
                validation['quality'] = 'Excellent'
                validation['rmsd_quality'] = 'Excellent match to reference'
            elif min_rmsd < self.rmsd_good:
                validation['quality'] = 'Good'
                validation['rmsd_quality'] = 'Good match to reference'
            elif min_rmsd < self.rmsd_acceptable:
                validation['quality'] = 'Acceptable'
                validation['rmsd_quality'] = 'Acceptable match to reference'
            else:
                validation['quality'] = 'Poor'
                validation['rmsd_quality'] = 'Poor match to reference'
        else:
            # Without reference, assess based on energy distribution
            affinities = [pose.get('affinity', 0) for pose in predicted_poses 
                         if 'affinity' in pose]
            if affinities:
                validation['affinity_range'] = {
                    'min': float(np.min(affinities)),
                    'max': float(np.max(affinities)),
                    'spread': float(np.max(affinities) - np.min(affinities))
                }
                
                # Good docking should have reasonable energy spread
                if validation['affinity_range']['spread'] > 1.0:
                    validation['quality'] = 'Good'
                else:
                    validation['quality'] = 'Acceptable'
        
        return validation
    
    def _validate_grid_box(self, predicted_box: Dict, 
                          reference_box: Optional[Dict] = None) -> Dict:
        """Validate grid box parameters"""
        validation = {
            'predicted': predicted_box,
            'quality': 'unknown',
            'is_valid': True,
            'errors': []
        }
        
        # Check parameter ranges
        for dim in ['size_x', 'size_y', 'size_z']:
            if dim not in predicted_box:
                validation['is_valid'] = False
                validation['errors'].append(f"Missing {dim}")
            elif not (15.0 <= predicted_box[dim] <= 30.0):
                validation['errors'].append(f"{dim}={predicted_box[dim]:.2f} outside valid range [15, 30]")
        
        for coord in ['center_x', 'center_y', 'center_z']:
            if coord not in predicted_box:
                validation['is_valid'] = False
                validation['errors'].append(f"Missing {coord}")
        
        if validation['is_valid'] and not validation['errors']:
            validation['quality'] = 'Valid'
        else:
            validation['quality'] = 'Invalid'
        
        # Compare with reference if available
        if reference_box:
            validation['reference'] = reference_box
            
            # Calculate center deviation
            pred_center = np.array([predicted_box['center_x'], 
                                   predicted_box['center_y'], 
                                   predicted_box['center_z']])
            ref_center = np.array([reference_box['center_x'], 
                                  reference_box['center_y'], 
                                  reference_box['center_z']])
            center_distance = np.linalg.norm(pred_center - ref_center)
            
            validation['center_deviation'] = float(center_distance)
            
            # Calculate size differences
            size_errors = []
            for dim in ['size_x', 'size_y', 'size_z']:
                error = abs(predicted_box[dim] - reference_box[dim])
                size_errors.append(error)
            
            validation['size_mae'] = float(np.mean(size_errors))
            
            # Quality assessment
            if center_distance < 2.0 and validation['size_mae'] < 2.0:
                validation['quality'] = 'Excellent'
            elif center_distance < 5.0 and validation['size_mae'] < 5.0:
                validation['quality'] = 'Good'
            else:
                validation['quality'] = 'Acceptable'
        
        return validation
    
    def _calculate_pose_clustering(self, poses: List[Dict]) -> float:
        """Calculate clustering score for pose diversity"""
        if len(poses) < 2:
            return 0.0
        
        # Extract centers of mass for each pose
        centers = []
        for pose in poses:
            if 'atoms' in pose:
                coords = np.array([[a['x'], a['y'], a['z']] for a in pose['atoms']])
                center = coords.mean(axis=0)
                centers.append(center)
        
        if len(centers) < 2:
            return 0.0
        
        # Calculate pairwise distances
        centers = np.array(centers)
        distances = cdist(centers, centers)
        
        # Mean pairwise distance (higher = more diverse)
        mean_distance = distances[np.triu_indices_from(distances, k=1)].mean()
        
        # Normalize to 0-1 score (assuming max distance ~20 Angstrom)
        clustering_score = min(mean_distance / 20.0, 1.0)
        
        return float(clustering_score)
    
    def _calculate_rmsd_to_reference(self, predicted_poses: List[Dict], 
                                    reference_poses: List[Dict]) -> np.ndarray:
        """Calculate RMSD between predicted and reference poses"""
        rmsd_values = []
        
        for pred_pose in predicted_poses:
            min_rmsd = float('inf')
            
            if 'atoms' not in pred_pose:
                continue
            
            pred_coords = np.array([[a['x'], a['y'], a['z']] for a in pred_pose['atoms']])
            
            for ref_pose in reference_poses:
                if 'atoms' not in ref_pose:
                    continue
                
                ref_coords = np.array([[a['x'], a['y'], a['z']] for a in ref_pose['atoms']])
                
                # Ensure same number of atoms
                n_atoms = min(len(pred_coords), len(ref_coords))
                if n_atoms == 0:
                    continue
                
                # Calculate RMSD
                rmsd = np.sqrt(np.mean(np.sum((pred_coords[:n_atoms] - ref_coords[:n_atoms])**2, axis=1)))
                min_rmsd = min(min_rmsd, rmsd)
            
            if min_rmsd != float('inf'):
                rmsd_values.append(min_rmsd)
        
        return np.array(rmsd_values) if rmsd_values else np.array([0.0])
    
    def _calculate_confidence_score(self, metrics: Dict) -> float:
        """Calculate overall confidence score (0-1)"""
        score = 0.0
        weights = 0.0
        
        # Binding affinity confidence
        if 'binding_affinity' in metrics:
            ba_score = metrics['binding_affinity'].get('reliability_score', 0.0)
            score += ba_score * 0.4
            weights += 0.4
        
        # Pose quality confidence
        if 'pose_quality' in metrics:
            quality = metrics['pose_quality'].get('quality', 'unknown')
            if quality == 'Excellent':
                pq_score = 1.0
            elif quality == 'Good':
                pq_score = 0.8
            elif quality == 'Acceptable':
                pq_score = 0.6
            else:
                pq_score = 0.3
            
            score += pq_score * 0.4
            weights += 0.4
        
        # Grid box quality confidence
        if 'grid_box_quality' in metrics:
            gb_valid = metrics['grid_box_quality'].get('is_valid', False)
            gb_score = 1.0 if gb_valid else 0.5
            score += gb_score * 0.2
            weights += 0.2
        
        return score / weights if weights > 0 else 0.0
    
    def _determine_quality_rating(self, metrics: Dict) -> str:
        """Determine overall quality rating"""
        confidence = metrics.get('confidence_score', 0.0)
        
        if confidence >= 0.85:
            return 'Excellent'
        elif confidence >= 0.70:
            return 'Good'
        elif confidence >= 0.50:
            return 'Acceptable'
        else:
            return 'Poor'
    
    def cross_validate_ml_model(self, ml_estimator, test_data: List[Dict]) -> Dict:
        """
        Cross-validate ML grid box estimator
        
        Args:
            ml_estimator: MLGridBoxEstimator instance
            test_data: Test samples with pocket and optimal grid box
            
        Returns:
            Cross-validation metrics
        """
        cv_results = {
            'n_samples': len(test_data),
            'parameter_metrics': {},
            'overall_performance': {}
        }
        
        predictions = []
        ground_truth = []
        
        for sample in test_data:
            pocket = sample['pocket']
            true_box = sample['optimal_grid_box']
            
            try:
                pred_box = ml_estimator.predict_grid_box(pocket)
                predictions.append(pred_box)
                ground_truth.append(true_box)
            except Exception as e:
                self.logger.error(f"Prediction failed: {e}")
                continue
        
        if not predictions:
            return cv_results
        
        # Calculate metrics for each parameter
        for param in ['center_x', 'center_y', 'center_z', 'size_x', 'size_y', 'size_z']:
            y_true = np.array([gt[param] for gt in ground_truth])
            y_pred = np.array([pred[param] for pred in predictions])
            
            mse = mean_squared_error(y_true, y_pred)
            mae = mean_absolute_error(y_true, y_pred)
            r2 = r2_score(y_true, y_pred)
            
            cv_results['parameter_metrics'][param] = {
                'mse': float(mse),
                'rmse': float(np.sqrt(mse)),
                'mae': float(mae),
                'r2': float(r2)
            }
        
        # Overall performance
        all_maes = [cv_results['parameter_metrics'][p]['mae'] for p in cv_results['parameter_metrics']]
        all_r2s = [cv_results['parameter_metrics'][p]['r2'] for p in cv_results['parameter_metrics']]
        
        cv_results['overall_performance'] = {
            'mean_mae': float(np.mean(all_maes)),
            'mean_r2': float(np.mean(all_r2s)),
            'quality_rating': 'Excellent' if np.mean(all_r2s) > 0.9 else 
                            'Good' if np.mean(all_r2s) > 0.7 else 
                            'Acceptable' if np.mean(all_r2s) > 0.5 else 'Poor'
        }
        
        return cv_results
    
    def generate_accuracy_report(self, validation_results: Dict, output_file: str):
        """
        Generate comprehensive accuracy report
        
        Args:
            validation_results: Validation results dictionary
            output_file: Path to output JSON file
        """
        report = {
            'summary': {
                'overall_quality': validation_results.get('overall_quality', 'unknown'),
                'confidence_score': validation_results.get('confidence_score', 0.0),
                'timestamp': str(np.datetime64('now'))
            },
            'detailed_metrics': validation_results
        }
        
        # Add interpretation
        report['interpretation'] = self._generate_interpretation(validation_results)
        
        # Save report
        with open(output_file, 'w') as f:
            json.dump(report, f, indent=2)
        
        self.logger.info(f"Accuracy report saved to {output_file}")
        
        return report
    
    def _generate_interpretation(self, results: Dict) -> Dict:
        """Generate human-readable interpretation of results"""
        interpretation = {
            'reliability': '',
            'recommendations': [],
            'warnings': []
        }
        
        confidence = results.get('confidence_score', 0.0)
        
        if confidence >= 0.85:
            interpretation['reliability'] = "High confidence - Results are highly reliable"
            interpretation['recommendations'].append("Results suitable for publication")
        elif confidence >= 0.70:
            interpretation['reliability'] = "Good confidence - Results are reliable"
            interpretation['recommendations'].append("Results suitable for further analysis")
        elif confidence >= 0.50:
            interpretation['reliability'] = "Moderate confidence - Use with caution"
            interpretation['recommendations'].append("Consider additional validation")
            interpretation['warnings'].append("Results may need experimental verification")
        else:
            interpretation['reliability'] = "Low confidence - Results may be unreliable"
            interpretation['recommendations'].append("Re-run analysis with different parameters")
            interpretation['warnings'].append("Experimental validation strongly recommended")
        
        return interpretation
