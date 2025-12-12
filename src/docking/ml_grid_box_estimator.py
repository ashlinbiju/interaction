"""
Machine Learning-Based Grid Box Estimator for AutoDock Vina
Uses trained ML models to predict optimal grid box parameters
"""

import numpy as np
import pickle
import os
import logging
from typing import Dict, List, Tuple, Optional
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
import joblib


class MLGridBoxEstimator:
    """
    ML-based grid box estimator using pocket features to predict optimal parameters
    """
    
    def __init__(self, model_path: Optional[str] = None):
        """
        Initialize ML Grid Box Estimator
        
        Args:
            model_path: Path to pre-trained model directory
        """
        self.logger = logging.getLogger(__name__)
        self.model_path = model_path or os.path.join(os.path.dirname(__file__), '../../models/grid_box')
        
        # Initialize models for each parameter
        self.models = {
            'center_x': None,
            'center_y': None,
            'center_z': None,
            'size_x': None,
            'size_y': None,
            'size_z': None
        }
        
        self.scaler = StandardScaler()
        self.is_trained = False
        
        # Try to load pre-trained models
        if os.path.exists(self.model_path):
            self.load_models()
    
    def extract_pocket_features(self, pocket: Dict) -> np.ndarray:
        """
        Extract features from pocket information for ML prediction
        
        Args:
            pocket: Pocket dictionary with properties
            
        Returns:
            Feature vector as numpy array
        """
        features = []
        
        # Geometric features
        center = pocket.get('center', [0.0, 0.0, 0.0])
        features.extend(center)  # 3 features
        
        dimensions = pocket.get('dimensions', [15.0, 15.0, 15.0])
        features.extend(dimensions)  # 3 features
        
        # Volume-based features
        volume = pocket.get('volume', 0.0)
        features.append(volume)  # 1 feature
        features.append(np.log1p(volume))  # Log-transformed volume
        
        # Surface area (approximate from volume)
        surface_area = pocket.get('surface_area', volume ** (2/3) * 6)
        features.append(surface_area)  # 1 feature
        
        # Sphericity (how sphere-like is the pocket)
        if volume > 0 and surface_area > 0:
            sphericity = (np.pi ** (1/3)) * ((6 * volume) ** (2/3)) / surface_area
        else:
            sphericity = 0.0
        features.append(sphericity)  # 1 feature
        
        # Pocket depth metrics
        if 'min_coords' in pocket and 'max_coords' in pocket:
            min_coords = np.array(pocket['min_coords'])
            max_coords = np.array(pocket['max_coords'])
            ranges = max_coords - min_coords
            features.extend(ranges)  # 3 features
            
            # Aspect ratios
            if ranges[0] > 0:
                features.append(ranges[1] / ranges[0])  # y/x ratio
                features.append(ranges[2] / ranges[0])  # z/x ratio
            else:
                features.extend([1.0, 1.0])
        else:
            features.extend([15.0, 15.0, 15.0, 1.0, 1.0])  # Default values
        
        # Number of residues
        n_residues = len(pocket.get('residues', []))
        features.append(n_residues)  # 1 feature
        features.append(np.log1p(n_residues))  # Log-transformed
        
        # Druggability score (if available from fpocket)
        druggability = pocket.get('druggability_score', 0.5)
        features.append(druggability)  # 1 feature
        
        # Hydrophobicity score
        hydrophobicity = pocket.get('hydrophobicity', 0.5)
        features.append(hydrophobicity)  # 1 feature
        
        # Number of alpha spheres (cavity points)
        n_alpha_spheres = pocket.get('n_alpha_spheres', 0)
        features.append(n_alpha_spheres)  # 1 feature
        
        # Pocket score (fpocket score)
        pocket_score = pocket.get('score', 0.0)
        features.append(pocket_score)  # 1 feature
        
        return np.array(features, dtype=np.float32)
    
    def prepare_training_data(self, training_samples: List[Dict]) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
        """
        Prepare training data from samples
        
        Args:
            training_samples: List of dicts with 'pocket' and 'optimal_grid_box' keys
            
        Returns:
            Tuple of (features, targets) where targets is a dict of parameter arrays
        """
        features_list = []
        targets = {key: [] for key in self.models.keys()}
        
        for sample in training_samples:
            pocket = sample['pocket']
            optimal_box = sample['optimal_grid_box']
            
            # Extract features
            feature_vector = self.extract_pocket_features(pocket)
            features_list.append(feature_vector)
            
            # Extract targets
            for param in self.models.keys():
                targets[param].append(optimal_box[param])
        
        X = np.array(features_list)
        y = {key: np.array(values) for key, values in targets.items()}
        
        return X, y
    
    def train_models(self, training_samples: List[Dict], 
                    test_size: float = 0.2, 
                    model_type: str = 'random_forest') -> Dict:
        """
        Train ML models for grid box prediction
        
        Args:
            training_samples: Training data with pocket and optimal grid box info
            test_size: Fraction of data for testing (0 to skip internal split)
            model_type: 'random_forest' or 'gradient_boosting'
            
        Returns:
            Dictionary of training metrics
        """
        self.logger.info(f"Training ML models with {len(training_samples)} samples...")
        
        # Prepare data
        X, y = self.prepare_training_data(training_samples)
        
        # Fit scaler
        self.scaler.fit(X)
        X_scaled = self.scaler.transform(X)
        
        # Training results
        results = {}
        
        # Train a model for each grid box parameter
        for param in self.models.keys():
            self.logger.info(f"Training model for {param}...")
            
            # Split data only if test_size > 0
            if test_size > 0:
                X_train, X_test, y_train, y_test = train_test_split(
                    X_scaled, y[param], test_size=test_size, random_state=42
                )
            else:
                # Use all data for training (external validation will be done separately)
                X_train = X_scaled
                X_test = X_scaled  # Use training data for metrics (will be overridden by external test)
                y_train = y[param]
                y_test = y[param]
            
            # Create model
            if model_type == 'random_forest':
                model = RandomForestRegressor(
                    n_estimators=100,
                    max_depth=15,
                    min_samples_split=5,
                    min_samples_leaf=2,
                    random_state=42,
                    n_jobs=-1
                )
            else:  # gradient_boosting
                model = GradientBoostingRegressor(
                    n_estimators=100,
                    max_depth=5,
                    learning_rate=0.1,
                    random_state=42
                )
            
            # Train
            model.fit(X_train, y_train)
            
            # Evaluate
            y_pred = model.predict(X_test)
            mse = mean_squared_error(y_test, y_pred)
            mae = mean_absolute_error(y_test, y_pred)
            r2 = r2_score(y_test, y_pred)
            
            # Cross-validation (only if we have enough samples)
            if len(X_train) >= 10:  # Need at least 10 samples for 5-fold CV
                cv_folds = min(5, len(X_train) // 2)  # Adjust folds based on data size
                cv_scores = cross_val_score(model, X_train, y_train, cv=cv_folds, 
                                           scoring='neg_mean_squared_error')
                cv_rmse = np.sqrt(-cv_scores.mean())
            else:
                cv_rmse = 0.0  # Not enough data for CV
            
            results[param] = {
                'mse': mse,
                'mae': mae,
                'r2': r2,
                'cv_rmse': cv_rmse,
                'n_train': len(X_train),
                'n_test': len(X_test)
            }
            
            self.models[param] = model
            
            self.logger.info(f"{param}: R²={r2:.4f}, MAE={mae:.4f}, RMSE={np.sqrt(mse):.4f}")
        
        self.is_trained = True
        
        return results
    
    def predict_grid_box(self, pocket: Dict) -> Dict:
        """
        Predict optimal grid box parameters using trained ML models
        
        Args:
            pocket: Pocket dictionary with properties
            
        Returns:
            Dictionary with predicted grid box parameters
        """
        if not self.is_trained:
            raise RuntimeError("Models not trained. Call train_models() first or load pre-trained models.")
        
        # Extract features
        features = self.extract_pocket_features(pocket)
        features_scaled = self.scaler.transform(features.reshape(1, -1))
        
        # Predict each parameter
        grid_box = {}
        for param, model in self.models.items():
            prediction = model.predict(features_scaled)[0]
            grid_box[param] = float(prediction)
        
        # Post-processing and validation
        grid_box = self._validate_and_adjust(grid_box)
        
        self.logger.info(f"Predicted grid box: center=({grid_box['center_x']:.2f}, "
                        f"{grid_box['center_y']:.2f}, {grid_box['center_z']:.2f}), "
                        f"size=({grid_box['size_x']:.2f}, {grid_box['size_y']:.2f}, "
                        f"{grid_box['size_z']:.2f})")
        
        return grid_box
    
    def _validate_and_adjust(self, grid_box: Dict) -> Dict:
        """
        Validate and adjust predicted grid box to ensure Vina compatibility
        """
        # Vina constraints
        MIN_SIZE = 15.0
        MAX_SIZE = 30.0
        
        # Adjust sizes
        for dim in ['size_x', 'size_y', 'size_z']:
            grid_box[dim] = max(MIN_SIZE, min(MAX_SIZE, grid_box[dim]))
        
        # Ensure center coordinates are reasonable
        for coord in ['center_x', 'center_y', 'center_z']:
            if abs(grid_box[coord]) > 500.0:  # Sanity check
                self.logger.warning(f"{coord} value seems extreme: {grid_box[coord]}")
        
        return grid_box
    
    def save_models(self, path: Optional[str] = None):
        """
        Save trained models to disk
        
        Args:
            path: Directory path to save models
        """
        save_path = path or self.model_path
        os.makedirs(save_path, exist_ok=True)
        
        # Save each model
        for param, model in self.models.items():
            if model is not None:
                model_file = os.path.join(save_path, f'{param}_model.pkl')
                joblib.dump(model, model_file)
        
        # Save scaler
        scaler_file = os.path.join(save_path, 'scaler.pkl')
        joblib.dump(self.scaler, scaler_file)
        
        # Save metadata
        metadata = {
            'is_trained': self.is_trained,
            'n_features': len(self.extract_pocket_features({'center': [0, 0, 0]}))
        }
        metadata_file = os.path.join(save_path, 'metadata.pkl')
        with open(metadata_file, 'wb') as f:
            pickle.dump(metadata, f)
        
        self.logger.info(f"Models saved to {save_path}")
    
    def load_models(self, path: Optional[str] = None):
        """
        Load trained models from disk
        
        Args:
            path: Directory path to load models from
        """
        load_path = path or self.model_path
        
        if not os.path.exists(load_path):
            self.logger.warning(f"Model path does not exist: {load_path}")
            return False
        
        try:
            # Load each model
            for param in self.models.keys():
                model_file = os.path.join(load_path, f'{param}_model.pkl')
                if os.path.exists(model_file):
                    self.models[param] = joblib.load(model_file)
            
            # Load scaler
            scaler_file = os.path.join(load_path, 'scaler.pkl')
            if os.path.exists(scaler_file):
                self.scaler = joblib.load(scaler_file)
            
            # Load metadata
            metadata_file = os.path.join(load_path, 'metadata.pkl')
            if os.path.exists(metadata_file):
                with open(metadata_file, 'rb') as f:
                    metadata = pickle.load(f)
                    self.is_trained = metadata.get('is_trained', False)
            
            self.logger.info(f"Models loaded from {load_path}")
            return True
            
        except Exception as e:
            self.logger.error(f"Failed to load models: {e}")
            return False
    
    def get_feature_importance(self) -> Dict[str, np.ndarray]:
        """
        Get feature importance from trained models
        
        Returns:
            Dictionary mapping parameter names to feature importance arrays
        """
        if not self.is_trained:
            return {}
        
        importance = {}
        for param, model in self.models.items():
            if hasattr(model, 'feature_importances_'):
                importance[param] = model.feature_importances_
        
        return importance
    
    def evaluate_on_test_set(self, test_samples: List[Dict]) -> Dict:
        """
        Evaluate trained models on a test set
        
        Args:
            test_samples: Test data with pocket and optimal grid box info
            
        Returns:
            Dictionary of evaluation metrics
        """
        if not self.is_trained:
            raise RuntimeError("Models not trained")
        
        X_test, y_test = self.prepare_training_data(test_samples)
        X_test_scaled = self.scaler.transform(X_test)
        
        results = {}
        
        for param in self.models.keys():
            model = self.models[param]
            y_pred = model.predict(X_test_scaled)
            y_true = y_test[param]
            
            mse = mean_squared_error(y_true, y_pred)
            mae = mean_absolute_error(y_true, y_pred)
            r2 = r2_score(y_true, y_pred)
            
            results[param] = {
                'mse': mse,
                'rmse': np.sqrt(mse),
                'mae': mae,
                'r2': r2
            }
        
        return results
