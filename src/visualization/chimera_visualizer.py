"""
ChimeraX Visualization Interface
Provides automated ChimeraX visualization for drug-protein interactions
"""

import os
import subprocess
import tempfile
from typing import List, Dict, Optional, Tuple
import logging

class ChimeraVisualizer:
    """
    Interface for ChimeraX molecular visualization
    """
    
    def __init__(self, chimera_path: Optional[str] = None):
        """
        Initialize ChimeraX visualizer
        
        Args:
            chimera_path: Path to ChimeraX executable
        """
        self.chimera_path = chimera_path or self._find_chimera()
        self.logger = logging.getLogger(__name__)
        
    def _find_chimera(self) -> Optional[str]:
        """
        Find ChimeraX executable
        """
        # Try common ChimeraX commands
        chimera_commands = ['chimerax', 'ChimeraX', 'chimera']
        
        for cmd in chimera_commands:
            try:
                import shutil
                if shutil.which(cmd):
                    return cmd
            except:
                continue
        
        # Try common installation paths
        common_paths = [
            '/usr/local/bin/chimerax',
            '/Applications/ChimeraX.app/Contents/bin/ChimeraX',
            'C:\\Program Files\\ChimeraX\\bin\\ChimeraX.exe',
            'C:\\ChimeraX\\ChimeraX.exe'
        ]
        
        for path in common_paths:
            if os.path.exists(path):
                return path
        
        return None
    
    def is_available(self) -> bool:
        """
        Check if ChimeraX is available
        """
        if not self.chimera_path:
            return False
        
        try:
            result = subprocess.run([self.chimera_path, '--version'], 
                                  capture_output=True, text=True, timeout=10)
            return result.returncode == 0
        except:
            return False
    
    def visualize_docking_results(self, protein_file: str, ligand_poses: List[str],
                                pockets: List[Dict], output_dir: str,
                                session_name: str = "docking_results") -> str:
        """
        Create ChimeraX visualization of docking results
        
        Args:
            protein_file: Path to protein PDB file
            ligand_poses: List of paths to ligand pose files
            pockets: List of detected pockets
            output_dir: Output directory for ChimeraX files
            session_name: Name for ChimeraX session
            
        Returns:
            Path to ChimeraX session file
        """
        if not self.is_available():
            raise RuntimeError("ChimeraX is not available")
        
        os.makedirs(output_dir, exist_ok=True)
        
        # Create ChimeraX script
        script_path = os.path.join(output_dir, f"{session_name}.cxc")
        session_path = os.path.join(output_dir, f"{session_name}.cxs")
        
        script_content = self._generate_chimera_script(
            protein_file, ligand_poses, pockets, session_path
        )
        
        with open(script_path, 'w') as f:
            f.write(script_content)
        
        # Run ChimeraX script
        try:
            result = subprocess.run([self.chimera_path, '--nogui', '--script', script_path],
                                  capture_output=True, text=True, timeout=120)
            
            if result.returncode != 0:
                self.logger.error(f"ChimeraX script failed: {result.stderr}")
                return None
            
            self.logger.info(f"ChimeraX session created: {session_path}")
            return session_path
            
        except subprocess.TimeoutExpired:
            self.logger.error("ChimeraX visualization timed out")
            return None
        except Exception as e:
            self.logger.error(f"ChimeraX visualization failed: {e}")
            return None
    
    def _generate_chimera_script(self, protein_file: str, ligand_poses: List[str],
                               pockets: List[Dict], session_path: str) -> str:
        """
        Generate ChimeraX script for visualization
        """
        script_lines = [
            "# ChimeraX script for drug-protein interaction visualization",
            "# Generated automatically",
            "",
            "# Clear everything",
            "close",
            "set bgColor white",
            "",
            "# Load protein",
            f"open {protein_file}",
            "",
            "# Style protein",
            "hide #1 atoms",
            "show #1 cartoons",
            "color #1 lightgray",
            "",
        ]
        
        # Add ligand poses
        for i, pose_file in enumerate(ligand_poses[:5]):  # Show top 5 poses
            model_id = i + 2  # Start from model #2
            script_lines.extend([
                f"# Load ligand pose {i+1}",
                f"open {pose_file}",
                f"show #{model_id} atoms",
                f"style #{model_id} stick",
                f"color #{model_id} {'green' if i == 0 else 'cyan' if i == 1 else 'magenta'}",
            ])
        
        # Add pocket visualization
        for i, pocket in enumerate(pockets[:3]):
            center = pocket.get('center', [0, 0, 0])
            dimensions = pocket.get('dimensions', [10, 10, 10])
            
            script_lines.extend([
                f"# Pocket {i+1} visualization",
                f"shape sphere center {center[0]:.2f},{center[1]:.2f},{center[2]:.2f} radius 2.0",
                f"color sel {'red' if i == 0 else 'orange' if i == 1 else 'yellow'}",
                f"transparency sel 70",
            ])
        
        # Add binding site highlighting
        script_lines.extend([
            "",
            "# Highlight binding site",
            "select #1 & ligand z<5",
            "show sel atoms",
            "style sel stick",
            "color sel byatom",
            "",
            "# Final adjustments",
            "lighting soft",
            "set silhouettes true",
            "",
            "# Save session",
            f"save {session_path}",
            "",
            "# Exit",
            "exit",
        ])
        
        return '\n'.join(script_lines)
    
    def create_surface_visualization(self, protein_file: str, ligand_file: str,
                                   output_dir: str) -> str:
        """
        Create surface-based visualization showing binding cavity
        
        Args:
            protein_file: Path to protein file
            ligand_file: Path to ligand file
            output_dir: Output directory
            
        Returns:
            Path to ChimeraX session file
        """
        os.makedirs(output_dir, exist_ok=True)
        
        script_path = os.path.join(output_dir, "surface_view.cxc")
        session_path = os.path.join(output_dir, "surface_view.cxs")
        
        script_lines = [
            "# Surface visualization",
            "close",
            "set bgColor white",
            "",
            f"open {protein_file}",
            f"open {ligand_file}",
            "",
            "# Create protein surface",
            "surface #1",
            "color #1 lightblue",
            "transparency #1 30",
            "",
            "# Show ligand",
            "show #2 atoms",
            "style #2 ball",
            "color #2 byatom",
            "",
            "# Create binding pocket surface",
            "select #1 & ligand z<8",
            "surface sel",
            "color sel orange",
            "transparency sel 50",
            "",
            "# Lighting and effects",
            "lighting soft",
            "set silhouettes true",
            "set depthCue true",
            "",
            f"save {session_path}",
            "exit"
        ]
        
        with open(script_path, 'w') as f:
            f.write('\n'.join(script_lines))
        
        try:
            subprocess.run([self.chimera_path, '--nogui', '--script', script_path],
                         capture_output=True, timeout=60)
            return session_path
        except Exception as e:
            self.logger.error(f"Surface visualization creation failed: {e}")
            return None
    
    def create_animation(self, protein_file: str, ligand_poses: List[str],
                        output_dir: str, animation_name: str = "docking_animation") -> str:
        """
        Create animation showing ligand binding process
        
        Args:
            protein_file: Path to protein file
            ligand_poses: List of ligand pose files (ordered by binding affinity)
            output_dir: Output directory
            animation_name: Name for animation files
            
        Returns:
            Path to animation file
        """
        os.makedirs(output_dir, exist_ok=True)
        
        script_path = os.path.join(output_dir, f"{animation_name}.cxc")
        movie_path = os.path.join(output_dir, f"{animation_name}.mp4")
        
        script_lines = [
            "# Docking animation",
            "close",
            "set bgColor white",
            "",
            f"open {protein_file}",
            "hide #1 atoms",
            "show #1 cartoons",
            "color #1 lightgray",
            "",
            "# Start movie recording",
            f"movie record {movie_path}",
            "",
        ]
        
        # Add frames for each pose
        for i, pose_file in enumerate(ligand_poses[:10]):  # Limit to 10 poses
            script_lines.extend([
                f"# Frame {i+1}",
                f"open {pose_file}",
                f"show #{i+2} atoms",
                f"style #{i+2} stick",
                f"color #{i+2} green",
                "wait 30",  # 30 frames pause
                f"close #{i+2}",
            ])
        
        script_lines.extend([
            "",
            "# Stop recording",
            "movie stop",
            "exit"
        ])
        
        with open(script_path, 'w') as f:
            f.write('\n'.join(script_lines))
        
        try:
            subprocess.run([self.chimera_path, '--nogui', '--script', script_path],
                         capture_output=True, timeout=300)
            return movie_path if os.path.exists(movie_path) else None
        except Exception as e:
            self.logger.error(f"Animation creation failed: {e}")
            return None
    
    def export_high_quality_image(self, session_file: str, output_path: str,
                                width: int = 1920, height: int = 1080) -> bool:
        """
        Export high-quality image from ChimeraX session
        
        Args:
            session_file: Path to ChimeraX session file
            output_path: Output image path
            width: Image width
            height: Image height
            
        Returns:
            Success status
        """
        script_lines = [
            f"open {session_file}",
            "lighting soft",
            "set silhouettes true",
            f"save {output_path} width {width} height {height} supersample 4",
            "exit"
        ]
        
        script_path = output_path.replace('.png', '_export.cxc')
        with open(script_path, 'w') as f:
            f.write('\n'.join(script_lines))
        
        try:
            subprocess.run([self.chimera_path, '--nogui', '--script', script_path],
                         capture_output=True, timeout=60)
            return os.path.exists(output_path)
        except Exception as e:
            self.logger.error(f"Image export failed: {e}")
            return False
