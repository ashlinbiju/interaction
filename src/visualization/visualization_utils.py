"""
Visualization Utilities
Common utilities for molecular visualization
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
import matplotlib.pyplot as plt
import seaborn as sns
from Bio.PDB import PDBParser
import logging

class VisualizationUtils:
    """
    Utility functions for molecular visualization
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def calculate_protein_ligand_interactions(self, protein_file: str, 
                                            ligand_coords: np.ndarray,
                                            cutoff: float = 4.0) -> List[Dict]:
        """
        Calculate protein-ligand interactions
        
        Args:
            protein_file: Path to protein PDB file
            ligand_coords: Ligand atom coordinates
            cutoff: Distance cutoff for interactions
            
        Returns:
            List of interaction dictionaries
        """
        interactions = []
        
        try:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure('protein', protein_file)
            
            for model in structure:
                for chain in model:
                    for residue in chain:
                        for atom in residue:
                            if atom.element == 'H':  # Skip hydrogens
                                continue
                            
                            # Calculate distances to ligand atoms
                            distances = np.linalg.norm(
                                ligand_coords - atom.coord, axis=1
                            )
                            min_distance = distances.min()
                            
                            if min_distance <= cutoff:
                                interaction_type = self._classify_interaction(
                                    atom, residue, min_distance
                                )
                                
                                interactions.append({
                                    'type': interaction_type,
                                    'residue': f"{chain.id} {residue.get_resname()}{residue.id[1]}",
                                    'atom': atom.name,
                                    'distance': min_distance,
                                    'coords': atom.coord.tolist()
                                })
        
        except Exception as e:
            self.logger.error(f"Interaction calculation failed: {e}")
        
        return interactions
    
    def _classify_interaction(self, atom, residue, distance: float) -> str:
        """
        Classify the type of protein-ligand interaction
        """
        residue_name = residue.get_resname()
        atom_name = atom.name
        
        # Hydrogen bonding
        if atom.element in ['N', 'O'] and distance <= 3.5:
            return 'hydrogen_bond'
        
        # Hydrophobic interactions
        hydrophobic_residues = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO']
        if residue_name in hydrophobic_residues and distance <= 4.0:
            return 'hydrophobic'
        
        # Aromatic interactions
        aromatic_residues = ['PHE', 'TYR', 'TRP', 'HIS']
        if residue_name in aromatic_residues and distance <= 4.5:
            return 'aromatic'
        
        # Electrostatic interactions
        charged_residues = ['ARG', 'LYS', 'ASP', 'GLU']
        if residue_name in charged_residues and distance <= 5.0:
            return 'electrostatic'
        
        return 'van_der_waals'
    
    def create_interaction_plot(self, interactions: List[Dict], 
                              output_path: str) -> str:
        """
        Create interaction frequency plot
        
        Args:
            interactions: List of interactions
            output_path: Output path for plot
            
        Returns:
            Path to created plot
        """
        try:
            # Count interaction types
            interaction_counts = {}
            for interaction in interactions:
                int_type = interaction['type']
                interaction_counts[int_type] = interaction_counts.get(int_type, 0) + 1
            
            # Create plot
            plt.figure(figsize=(10, 6))
            
            types = list(interaction_counts.keys())
            counts = list(interaction_counts.values())
            
            colors = plt.cm.Set3(np.linspace(0, 1, len(types)))
            bars = plt.bar(types, counts, color=colors)
            
            plt.title('Protein-Ligand Interaction Types', fontsize=16, fontweight='bold')
            plt.xlabel('Interaction Type', fontsize=12)
            plt.ylabel('Count', fontsize=12)
            plt.xticks(rotation=45, ha='right')
            
            # Add value labels on bars
            for bar, count in zip(bars, counts):
                plt.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.1,
                        str(count), ha='center', va='bottom', fontweight='bold')
            
            plt.tight_layout()
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            plt.close()
            
            return output_path
            
        except Exception as e:
            self.logger.error(f"Plot creation failed: {e}")
            return None
    
    def create_binding_affinity_plot(self, docking_results: List[Dict], 
                                   output_path: str) -> str:
        """
        Create binding affinity comparison plot
        
        Args:
            docking_results: List of docking results for different pockets
            output_path: Output path for plot
            
        Returns:
            Path to created plot
        """
        try:
            pocket_ids = []
            affinities = []
            volumes = []
            
            for result in docking_results:
                if result.get('success', False):
                    pocket_ids.append(f"Pocket {result.get('pocket_id', 'N/A')}")
                    affinities.append(result.get('best_affinity', 0))
                    pocket_info = result.get('pocket_info', {})
                    volumes.append(pocket_info.get('volume', 0))
            
            if not affinities:
                return None
            
            # Create subplot
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
            
            # Binding affinity plot
            colors = plt.cm.viridis(np.linspace(0, 1, len(pocket_ids)))
            bars1 = ax1.bar(pocket_ids, affinities, color=colors)
            ax1.set_title('Binding Affinity by Pocket', fontsize=14, fontweight='bold')
            ax1.set_xlabel('Pocket', fontsize=12)
            ax1.set_ylabel('Binding Affinity (kcal/mol)', fontsize=12)
            ax1.tick_params(axis='x', rotation=45)
            
            # Add value labels
            for bar, affinity in zip(bars1, affinities):
                ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() - 0.5,
                        f'{affinity:.1f}', ha='center', va='top', fontweight='bold')
            
            # Pocket volume plot
            bars2 = ax2.bar(pocket_ids, volumes, color=colors)
            ax2.set_title('Pocket Volume', fontsize=14, fontweight='bold')
            ax2.set_xlabel('Pocket', fontsize=12)
            ax2.set_ylabel('Volume (Ų)', fontsize=12)
            ax2.tick_params(axis='x', rotation=45)
            
            # Add value labels
            for bar, volume in zip(bars2, volumes):
                ax2.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 10,
                        f'{volume:.0f}', ha='center', va='bottom', fontweight='bold')
            
            plt.tight_layout()
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            plt.close()
            
            return output_path
            
        except Exception as e:
            self.logger.error(f"Affinity plot creation failed: {e}")
            return None
    
    def create_pocket_properties_heatmap(self, pockets: List[Dict], 
                                       output_path: str) -> str:
        """
        Create heatmap of pocket properties
        
        Args:
            pockets: List of pocket dictionaries
            output_path: Output path for heatmap
            
        Returns:
            Path to created heatmap
        """
        try:
            if not pockets:
                return None
            
            # Extract properties
            properties = []
            pocket_names = []
            
            for i, pocket in enumerate(pockets):
                pocket_names.append(f'Pocket {i+1}')
                
                props = {
                    'Volume': pocket.get('volume', 0),
                    'Points': pocket.get('n_points', 0),
                    'Residues': len(pocket.get('residues', [])),
                    'X_dim': pocket.get('dimensions', [0, 0, 0])[0],
                    'Y_dim': pocket.get('dimensions', [0, 0, 0])[1],
                    'Z_dim': pocket.get('dimensions', [0, 0, 0])[2]
                }
                properties.append(props)
            
            # Create DataFrame
            import pandas as pd
            df = pd.DataFrame(properties, index=pocket_names)
            
            # Normalize data for better visualization
            df_norm = (df - df.min()) / (df.max() - df.min())
            
            # Create heatmap
            plt.figure(figsize=(10, 8))
            sns.heatmap(df_norm.T, annot=True, cmap='viridis', 
                       cbar_kws={'label': 'Normalized Value'})
            
            plt.title('Pocket Properties Heatmap', fontsize=16, fontweight='bold')
            plt.xlabel('Pockets', fontsize=12)
            plt.ylabel('Properties', fontsize=12)
            plt.tight_layout()
            
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            plt.close()
            
            return output_path
            
        except Exception as e:
            self.logger.error(f"Heatmap creation failed: {e}")
            return None
    
    def generate_visualization_report(self, protein_file: str, 
                                    docking_results: List[Dict],
                                    pockets: List[Dict],
                                    output_dir: str) -> str:
        """
        Generate comprehensive visualization report
        
        Args:
            protein_file: Path to protein file
            docking_results: Docking results
            pockets: Detected pockets
            output_dir: Output directory
            
        Returns:
            Path to HTML report
        """
        import os
        
        report_path = os.path.join(output_dir, 'visualization_report.html')
        
        # Create plots
        plots = {}
        
        if docking_results:
            affinity_plot = self.create_binding_affinity_plot(
                docking_results, os.path.join(output_dir, 'affinity_plot.png')
            )
            if affinity_plot:
                plots['affinity'] = affinity_plot
        
        if pockets:
            heatmap = self.create_pocket_properties_heatmap(
                pockets, os.path.join(output_dir, 'pocket_heatmap.png')
            )
            if heatmap:
                plots['heatmap'] = heatmap
        
        # Generate HTML report
        html_content = self._generate_html_report(protein_file, docking_results, 
                                                pockets, plots)
        
        try:
            with open(report_path, 'w') as f:
                f.write(html_content)
            
            return report_path
            
        except Exception as e:
            self.logger.error(f"Report generation failed: {e}")
            return None
    
    def _generate_html_report(self, protein_file: str, docking_results: List[Dict],
                            pockets: List[Dict], plots: Dict) -> str:
        """
        Generate HTML report content
        """
        html = f"""
        <!DOCTYPE html>
        <html>
        <head>
            <title>Drug-Protein Interaction Analysis Report</title>
            <style>
                body {{ font-family: Arial, sans-serif; margin: 40px; }}
                h1 {{ color: #2c3e50; }}
                h2 {{ color: #34495e; }}
                .summary {{ background-color: #ecf0f1; padding: 20px; border-radius: 5px; }}
                .pocket {{ margin: 20px 0; padding: 15px; border-left: 4px solid #3498db; }}
                .result {{ margin: 20px 0; padding: 15px; border-left: 4px solid #27ae60; }}
                table {{ border-collapse: collapse; width: 100%; }}
                th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
                th {{ background-color: #f2f2f2; }}
                img {{ max-width: 100%; height: auto; }}
            </style>
        </head>
        <body>
            <h1>Drug-Protein Interaction Analysis Report</h1>
            
            <div class="summary">
                <h2>Summary</h2>
                <p><strong>Protein:</strong> {os.path.basename(protein_file)}</p>
                <p><strong>Pockets Detected:</strong> {len(pockets)}</p>
                <p><strong>Docking Results:</strong> {len([r for r in docking_results if r.get('success', False)])}</p>
            </div>
            
            <h2>Detected Pockets</h2>
        """
        
        # Add pocket information
        for i, pocket in enumerate(pockets[:5]):  # Show top 5 pockets
            center = pocket.get('center', [0, 0, 0])
            volume = pocket.get('volume', 0)
            residues = pocket.get('residues', [])[:10]  # Show first 10 residues
            
            html += f"""
            <div class="pocket">
                <h3>Pocket {i+1}</h3>
                <p><strong>Volume:</strong> {volume:.1f} Ų</p>
                <p><strong>Center:</strong> ({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f})</p>
                <p><strong>Key Residues:</strong> {', '.join(residues)}</p>
            </div>
            """
        
        # Add docking results
        html += "<h2>Docking Results</h2>"
        
        successful_results = [r for r in docking_results if r.get('success', False)]
        if successful_results:
            html += """
            <table>
                <tr>
                    <th>Pocket</th>
                    <th>Best Affinity (kcal/mol)</th>
                    <th>Binding Modes</th>
                    <th>Pocket Volume (Ų)</th>
                </tr>
            """
            
            for result in successful_results[:10]:  # Show top 10 results
                pocket_id = result.get('pocket_id', 'N/A')
                affinity = result.get('best_affinity', 0)
                modes = len(result.get('binding_modes', []))
                pocket_info = result.get('pocket_info', {})
                volume = pocket_info.get('volume', 0)
                
                html += f"""
                <tr>
                    <td>Pocket {pocket_id}</td>
                    <td>{affinity:.2f}</td>
                    <td>{modes}</td>
                    <td>{volume:.1f}</td>
                </tr>
                """
            
            html += "</table>"
        else:
            html += "<p>No successful docking results found.</p>"
        
        # Add plots
        if plots:
            html += "<h2>Analysis Plots</h2>"
            
            if 'affinity' in plots:
                html += f"""
                <h3>Binding Affinity Analysis</h3>
                <img src="{os.path.basename(plots['affinity'])}" alt="Binding Affinity Plot">
                """
            
            if 'heatmap' in plots:
                html += f"""
                <h3>Pocket Properties</h3>
                <img src="{os.path.basename(plots['heatmap'])}" alt="Pocket Properties Heatmap">
                """
        
        html += """
            <h2>Recommendations</h2>
            <ul>
        """
        
        # Add recommendations based on results
        if successful_results:
            best_result = min(successful_results, key=lambda x: x.get('best_affinity', float('inf')))
            html += f"<li>Best binding pocket: Pocket {best_result.get('pocket_id')} with affinity {best_result.get('best_affinity', 0):.2f} kcal/mol</li>"
        
        if len(pockets) > 1:
            html += "<li>Multiple binding pockets detected - consider selectivity analysis</li>"
        
        html += """
                <li>Validate results with experimental data when available</li>
                <li>Consider molecular dynamics simulations for detailed analysis</li>
            </ul>
            
        </body>
        </html>
        """
        
        return html
