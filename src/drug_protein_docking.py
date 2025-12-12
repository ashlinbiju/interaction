"""
Main Drug-Protein Docking Interface
Unified interface for the entire drug-protein interaction pipeline
"""

import os
import logging
import tempfile
from typing import List, Dict, Optional, Tuple
import numpy as np

from pocket_detection import PocketDetector
from docking import VinaDocking, GridBoxEstimator, LigandPreparation
from visualization import PyMOLVisualizer, ChimeraVisualizer, VisualizationUtils
from utils import FileUtils, ValidationUtils

class DrugProteinDocking:
    """
    Main class for drug-protein interaction prediction and visualization
    """
    
    def __init__(self, work_dir: Optional[str] = None, 
                 pocket_method: str = 'geometry',
                 visualization_tool: str = 'pymol'):
        """
        Initialize the drug-protein docking system
        
        Args:
            work_dir: Working directory for temporary files
            pocket_method: Pocket detection method ('geometry', 'fpocket', 'hybrid')
            visualization_tool: Visualization tool ('pymol', 'chimera', 'both')
        """
        self.work_dir = work_dir or tempfile.mkdtemp(prefix='drug_protein_')
        self.pocket_method = pocket_method
        self.visualization_tool = visualization_tool
        
        # Initialize components
        self.pocket_detector = PocketDetector(method=pocket_method)
        self.vina_docking = VinaDocking()
        self.grid_estimator = GridBoxEstimator()
        self.ligand_prep = LigandPreparation()
        self.file_utils = FileUtils()
        self.validation_utils = ValidationUtils()
        
        # Initialize visualizers
        self.pymol_viz = PyMOLVisualizer() if visualization_tool in ['pymol', 'both'] else None
        self.chimera_viz = ChimeraVisualizer() if visualization_tool in ['chimera', 'both'] else None
        self.viz_utils = VisualizationUtils()
        
        # Setup logging
        self.logger = logging.getLogger(__name__)
        self._setup_logging()
        
        # Storage for current session data
        self.protein_file = None
        self.ligand_file = None
        self.detected_pockets = []
        self.docking_results = []
        
        self.logger.info(f"DrugProteinDocking initialized with work_dir: {self.work_dir}")
    
    def _setup_logging(self):
        """Setup logging configuration"""
        log_file = os.path.join(self.work_dir, 'docking_log.txt')
        
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler(log_file),
                logging.StreamHandler()
            ]
        )
    
    def load_protein(self, protein_file: str) -> bool:
        """
        Load and validate protein structure
        
        Args:
            protein_file: Path to protein PDB file
            
        Returns:
            Success status
        """
        if not os.path.exists(protein_file):
            self.logger.error(f"Protein file not found: {protein_file}")
            return False
        
        # Validate protein file
        is_valid, error_msg = self.validation_utils.validate_protein_file(protein_file)
        if not is_valid:
            self.logger.error(f"Invalid protein file: {error_msg}")
            return False
        
        self.protein_file = protein_file
        self.logger.info(f"Protein loaded: {protein_file}")
        return True
    
    def load_ligand(self, ligand_file: str) -> bool:
        """
        Load and validate ligand structure
        
        Args:
            ligand_file: Path to ligand file (SDF, MOL, MOL2, etc.)
            
        Returns:
            Success status
        """
        if not os.path.exists(ligand_file):
            self.logger.error(f"Ligand file not found: {ligand_file}")
            return False
        
        # Validate ligand file
        is_valid, error_msg = self.ligand_prep.validate_ligand_file(ligand_file)
        if not is_valid:
            self.logger.error(f"Invalid ligand file: {error_msg}")
            return False
        
        self.ligand_file = ligand_file
        self.logger.info(f"Ligand loaded: {ligand_file}")
        return True
    
    def detect_binding_pockets(self, min_volume: float = 200.0) -> List[Dict]:
        """
        Detect binding pockets in the loaded protein
        
        Args:
            min_volume: Minimum pocket volume threshold
            
        Returns:
            List of detected pockets
        """
        if not self.protein_file:
            raise ValueError("No protein loaded. Call load_protein() first.")
        
        self.logger.info(f"Detecting pockets using {self.pocket_method} method...")
        
        self.detected_pockets = self.pocket_detector.detect_pockets(
            self.protein_file, min_volume
        )
        
        self.logger.info(f"Detected {len(self.detected_pockets)} pockets")
        
        # Log pocket information
        for i, pocket in enumerate(self.detected_pockets):
            center = pocket.get('center', [0, 0, 0])
            volume = pocket.get('volume', 0)
            self.logger.info(f"Pocket {i+1}: Volume={volume:.1f}, Center=({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f})")
        
        return self.detected_pockets
    
    def dock_ligand_to_pockets(self, top_n_pockets: int = 3, 
                              exhaustiveness: int = 8) -> List[Dict]:
        """
        Dock ligand to top N pockets
        
        Args:
            top_n_pockets: Number of top pockets to dock to
            exhaustiveness: Vina search exhaustiveness
            
        Returns:
            List of docking results
        """
        if not self.protein_file or not self.ligand_file:
            raise ValueError("Both protein and ligand must be loaded")
        
        if not self.detected_pockets:
            self.logger.info("No pockets detected, running pocket detection...")
            self.detect_binding_pockets()
        
        if not self.detected_pockets:
            raise ValueError("No binding pockets found")
        
        # Prepare protein and ligand files
        protein_pdbqt = os.path.join(self.work_dir, 'protein.pdbqt')
        ligand_pdbqt = os.path.join(self.work_dir, 'ligand.pdbqt')
        
        self.logger.info("Preparing protein PDBQT file...")
        if not self.vina_docking.prepare_protein_pdbqt(self.protein_file, protein_pdbqt):
            raise RuntimeError("Failed to prepare protein PDBQT file")
        
        self.logger.info("Preparing ligand PDBQT file...")
        if not self.ligand_prep.prepare_ligand_pdbqt(self.ligand_file, ligand_pdbqt):
            raise RuntimeError("Failed to prepare ligand PDBQT file")
        
        # Dock to top pockets
        pockets_to_dock = self.detected_pockets[:top_n_pockets]
        
        self.logger.info(f"Docking to top {len(pockets_to_dock)} pockets...")
        
        self.docking_results = self.vina_docking.dock_with_multiple_pockets(
            protein_pdbqt, ligand_pdbqt, pockets_to_dock, self.work_dir
        )
        
        # Log results
        successful_results = [r for r in self.docking_results if r.get('success', False)]
        self.logger.info(f"Successful docking results: {len(successful_results)}")
        
        for result in successful_results:
            pocket_id = result.get('pocket_id', 'N/A')
            affinity = result.get('best_affinity', 0)
            self.logger.info(f"Pocket {pocket_id}: Best affinity = {affinity:.2f} kcal/mol")
        
        return self.docking_results
    
    def dock_with_auto_detection(self, min_volume: float = 200.0,
                                top_n_pockets: int = 3,
                                exhaustiveness: int = 8) -> Dict:
        """
        Complete automated docking workflow
        
        Args:
            min_volume: Minimum pocket volume
            top_n_pockets: Number of pockets to dock to
            exhaustiveness: Vina exhaustiveness
            
        Returns:
            Complete results dictionary
        """
        self.logger.info("Starting automated docking workflow...")
        
        # Step 1: Detect pockets
        pockets = self.detect_binding_pockets(min_volume)
        
        # Step 2: Dock to pockets
        docking_results = self.dock_ligand_to_pockets(top_n_pockets, exhaustiveness)
        
        # Step 3: Analyze results
        analysis = self.analyze_results()
        
        # Step 4: Create visualizations
        visualization_files = self.create_visualizations()
        
        # Compile complete results
        complete_results = {
            'protein_file': self.protein_file,
            'ligand_file': self.ligand_file,
            'detected_pockets': pockets,
            'docking_results': docking_results,
            'analysis': analysis,
            'visualizations': visualization_files,
            'work_dir': self.work_dir
        }
        
        self.logger.info("Automated docking workflow completed successfully!")
        return complete_results
    
    def analyze_results(self) -> Dict:
        """
        Analyze docking results and provide insights
        
        Returns:
            Analysis dictionary
        """
        if not self.docking_results:
            return {}
        
        successful_results = [r for r in self.docking_results if r.get('success', False)]
        
        if not successful_results:
            return {'status': 'no_successful_docking'}
        
        # Find best result
        best_result = min(successful_results, key=lambda x: x.get('best_affinity', float('inf')))
        
        # Calculate statistics
        affinities = [r.get('best_affinity', 0) for r in successful_results]
        
        analysis = {
            'status': 'success',
            'total_pockets_tested': len(self.docking_results),
            'successful_dockings': len(successful_results),
            'best_pocket': best_result.get('pocket_id'),
            'best_affinity': best_result.get('best_affinity'),
            'mean_affinity': np.mean(affinities),
            'std_affinity': np.std(affinities),
            'affinity_range': [min(affinities), max(affinities)],
            'recommended_pocket': best_result.get('pocket_id'),
            'binding_modes_count': len(best_result.get('binding_modes', []))
        }
        
        # Add ligand properties
        if self.ligand_file:
            ligand_props = self.ligand_prep.calculate_ligand_properties(self.ligand_file)
            analysis['ligand_properties'] = ligand_props
        
        # Add recommendations
        recommendations = []
        
        if analysis['best_affinity'] < -7.0:
            recommendations.append("Strong binding predicted (< -7.0 kcal/mol)")
        elif analysis['best_affinity'] < -5.0:
            recommendations.append("Moderate binding predicted (-5.0 to -7.0 kcal/mol)")
        else:
            recommendations.append("Weak binding predicted (> -5.0 kcal/mol)")
        
        if len(successful_results) > 1:
            recommendations.append("Multiple binding sites found - consider selectivity")
        
        if ligand_props and ligand_props.get('drug_like', False):
            recommendations.append("Ligand passes drug-likeness criteria")
        
        analysis['recommendations'] = recommendations
        
        return analysis
    
    def create_visualizations(self) -> Dict:
        """
        Create molecular visualizations
        
        Returns:
            Dictionary of visualization file paths
        """
        viz_files = {}
        viz_dir = os.path.join(self.work_dir, 'visualizations')
        os.makedirs(viz_dir, exist_ok=True)
        
        try:
            # Create analysis plots
            if self.docking_results:
                affinity_plot = self.viz_utils.create_binding_affinity_plot(
                    self.docking_results, os.path.join(viz_dir, 'binding_affinity.png')
                )
                if affinity_plot:
                    viz_files['affinity_plot'] = affinity_plot
            
            if self.detected_pockets:
                heatmap = self.viz_utils.create_pocket_properties_heatmap(
                    self.detected_pockets, os.path.join(viz_dir, 'pocket_heatmap.png')
                )
                if heatmap:
                    viz_files['pocket_heatmap'] = heatmap
            
            # Create PyMOL visualizations
            if self.pymol_viz and self.pymol_viz.is_available():
                self.logger.info("Creating PyMOL visualizations...")
                
                # Get ligand pose files
                pose_files = []
                for result in self.docking_results:
                    if result.get('success', False):
                        output_pdbqt = result.get('output_pdbqt')
                        if output_pdbqt and os.path.exists(output_pdbqt):
                            pose_files.append(output_pdbqt)
                
                if pose_files:
                    pymol_session = self.pymol_viz.visualize_docking_results(
                        self.protein_file, pose_files, self.detected_pockets, viz_dir
                    )
                    if pymol_session:
                        viz_files['pymol_session'] = pymol_session
                    
                    # Export images
                    if pymol_session:
                        images = self.pymol_viz.export_images(pymol_session, viz_dir)
                        viz_files['pymol_images'] = images
            
            # Create ChimeraX visualizations
            if self.chimera_viz and self.chimera_viz.is_available():
                self.logger.info("Creating ChimeraX visualizations...")
                
                pose_files = []
                for result in self.docking_results:
                    if result.get('success', False):
                        output_pdbqt = result.get('output_pdbqt')
                        if output_pdbqt and os.path.exists(output_pdbqt):
                            pose_files.append(output_pdbqt)
                
                if pose_files:
                    chimera_session = self.chimera_viz.visualize_docking_results(
                        self.protein_file, pose_files, self.detected_pockets, viz_dir
                    )
                    if chimera_session:
                        viz_files['chimera_session'] = chimera_session
            
            # Generate HTML report
            report = self.viz_utils.generate_visualization_report(
                self.protein_file, self.docking_results, self.detected_pockets, viz_dir
            )
            if report:
                viz_files['html_report'] = report
            
        except Exception as e:
            self.logger.error(f"Visualization creation failed: {e}")
        
        return viz_files
    
    def get_best_binding_pose(self) -> Optional[Dict]:
        """
        Get the best binding pose from docking results
        
        Returns:
            Best binding pose information
        """
        if not self.docking_results:
            return None
        
        successful_results = [r for r in self.docking_results if r.get('success', False)]
        if not successful_results:
            return None
        
        best_result = min(successful_results, key=lambda x: x.get('best_affinity', float('inf')))
        
        return {
            'pocket_id': best_result.get('pocket_id'),
            'affinity': best_result.get('best_affinity'),
            'binding_modes': best_result.get('binding_modes', []),
            'poses': best_result.get('poses', []),
            'output_file': best_result.get('output_pdbqt'),
            'pocket_info': best_result.get('pocket_info', {})
        }
    
    def export_results(self, output_dir: str) -> str:
        """
        Export all results to specified directory
        
        Args:
            output_dir: Directory to export results
            
        Returns:
            Path to results summary file
        """
        os.makedirs(output_dir, exist_ok=True)
        
        # Copy important files
        if self.protein_file:
            self.file_utils.copy_file(self.protein_file, 
                                    os.path.join(output_dir, 'protein.pdb'))
        
        if self.ligand_file:
            self.file_utils.copy_file(self.ligand_file, 
                                    os.path.join(output_dir, 'ligand.sdf'))
        
        # Copy visualization files
        viz_source = os.path.join(self.work_dir, 'visualizations')
        if os.path.exists(viz_source):
            viz_dest = os.path.join(output_dir, 'visualizations')
            self.file_utils.copy_directory(viz_source, viz_dest)
        
        # Create results summary
        summary_file = os.path.join(output_dir, 'results_summary.txt')
        self._create_results_summary(summary_file)
        
        self.logger.info(f"Results exported to: {output_dir}")
        return summary_file
    
    def _create_results_summary(self, summary_file: str):
        """Create text summary of results"""
        with open(summary_file, 'w') as f:
            f.write("Drug-Protein Interaction Analysis Results\n")
            f.write("=" * 50 + "\n\n")
            
            f.write(f"Protein: {os.path.basename(self.protein_file) if self.protein_file else 'N/A'}\n")
            f.write(f"Ligand: {os.path.basename(self.ligand_file) if self.ligand_file else 'N/A'}\n")
            f.write(f"Pockets detected: {len(self.detected_pockets)}\n")
            f.write(f"Successful dockings: {len([r for r in self.docking_results if r.get('success', False)])}\n\n")
            
            if self.detected_pockets:
                f.write("Detected Pockets:\n")
                f.write("-" * 20 + "\n")
                for i, pocket in enumerate(self.detected_pockets):
                    center = pocket.get('center', [0, 0, 0])
                    volume = pocket.get('volume', 0)
                    f.write(f"Pocket {i+1}: Volume={volume:.1f} Ų, Center=({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f})\n")
                f.write("\n")
            
            successful_results = [r for r in self.docking_results if r.get('success', False)]
            if successful_results:
                f.write("Docking Results:\n")
                f.write("-" * 20 + "\n")
                for result in successful_results:
                    pocket_id = result.get('pocket_id', 'N/A')
                    affinity = result.get('best_affinity', 0)
                    modes = len(result.get('binding_modes', []))
                    f.write(f"Pocket {pocket_id}: Affinity={affinity:.2f} kcal/mol, Modes={modes}\n")
                f.write("\n")
            
            # Add analysis if available
            analysis = self.analyze_results()
            if analysis.get('status') == 'success':
                f.write("Analysis Summary:\n")
                f.write("-" * 20 + "\n")
                f.write(f"Best binding pocket: {analysis.get('recommended_pocket')}\n")
                f.write(f"Best affinity: {analysis.get('best_affinity', 0):.2f} kcal/mol\n")
                f.write(f"Mean affinity: {analysis.get('mean_affinity', 0):.2f} kcal/mol\n")
                
                recommendations = analysis.get('recommendations', [])
                if recommendations:
                    f.write("\nRecommendations:\n")
                    for rec in recommendations:
                        f.write(f"- {rec}\n")
    
    def cleanup(self):
        """Clean up temporary files"""
        if os.path.exists(self.work_dir):
            import shutil
            shutil.rmtree(self.work_dir)
            self.logger.info(f"Cleaned up work directory: {self.work_dir}")
    
    def __enter__(self):
        """Context manager entry"""
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit with cleanup"""
        self.cleanup()
