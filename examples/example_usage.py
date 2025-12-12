"""
Example Usage of Drug-Protein Interaction System
Demonstrates how to use the automated docking pipeline
"""

import os
import sys
import logging

# Add src to path
sys.path.append(os.path.join(os.path.dirname(__file__), '..', 'src'))

from drug_protein_docking import DrugProteinDocking

def main():
    """
    Example workflow for drug-protein interaction analysis
    """
    # Setup logging
    logging.basicConfig(level=logging.INFO)
    
    # Example file paths (replace with your actual files)
    protein_file = "data/example_protein.pdb"  # Your protein PDB file
    ligand_file = "data/example_ligand.sdf"    # Your ligand file
    
    # Check if example files exist
    if not os.path.exists(protein_file):
        print(f"Please place your protein PDB file at: {protein_file}")
        return
    
    if not os.path.exists(ligand_file):
        print(f"Please place your ligand file at: {ligand_file}")
        return
    
    # Initialize the docking system
    print("Initializing Drug-Protein Docking System...")
    with DrugProteinDocking(
        pocket_method='geometry',  # or 'fpocket' if available
        visualization_tool='pymol'  # or 'chimera' or 'both'
    ) as docking:
        
        # Load protein and ligand
        print("Loading protein and ligand files...")
        if not docking.load_protein(protein_file):
            print("Failed to load protein file")
            return
        
        if not docking.load_ligand(ligand_file):
            print("Failed to load ligand file")
            return
        
        # Run complete automated workflow
        print("Running automated docking workflow...")
        results = docking.dock_with_auto_detection(
            min_volume=200.0,      # Minimum pocket volume
            top_n_pockets=3,       # Number of pockets to dock to
            exhaustiveness=8       # Vina search exhaustiveness
        )
        
        # Print results summary
        print("\n" + "="*50)
        print("DOCKING RESULTS SUMMARY")
        print("="*50)
        
        analysis = results.get('analysis', {})
        if analysis.get('status') == 'success':
            print(f"Best binding pocket: {analysis.get('recommended_pocket')}")
            print(f"Best affinity: {analysis.get('best_affinity', 0):.2f} kcal/mol")
            print(f"Binding strength: {classify_binding_strength(analysis.get('best_affinity', 0))}")
            
            # Print recommendations
            recommendations = analysis.get('recommendations', [])
            if recommendations:
                print("\nRecommendations:")
                for rec in recommendations:
                    print(f"- {rec}")
        
        # Export results
        output_dir = "results"
        print(f"\nExporting results to: {output_dir}")
        summary_file = docking.export_results(output_dir)
        
        print(f"Results exported successfully!")
        print(f"Summary file: {summary_file}")
        
        # Print visualization files
        viz_files = results.get('visualizations', {})
        if viz_files:
            print("\nVisualization files created:")
            for viz_type, file_path in viz_files.items():
                if file_path:
                    print(f"- {viz_type}: {file_path}")

def classify_binding_strength(affinity: float) -> str:
    """Classify binding strength based on affinity"""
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

def example_step_by_step():
    """
    Example of step-by-step usage
    """
    print("Step-by-step example:")
    
    with DrugProteinDocking() as docking:
        # Step 1: Load files
        docking.load_protein("data/example_protein.pdb")
        docking.load_ligand("data/example_ligand.sdf")
        
        # Step 2: Detect pockets
        pockets = docking.detect_binding_pockets(min_volume=200.0)
        print(f"Detected {len(pockets)} pockets")
        
        # Step 3: Dock to pockets
        docking_results = docking.dock_ligand_to_pockets(top_n_pockets=3)
        print(f"Docking completed for {len(docking_results)} pockets")
        
        # Step 4: Analyze results
        analysis = docking.analyze_results()
        print(f"Best pocket: {analysis.get('recommended_pocket')}")
        
        # Step 5: Create visualizations
        viz_files = docking.create_visualizations()
        print(f"Created {len(viz_files)} visualization files")
        
        # Step 6: Get best pose
        best_pose = docking.get_best_binding_pose()
        if best_pose:
            print(f"Best pose affinity: {best_pose['affinity']:.2f} kcal/mol")

if __name__ == "__main__":
    print("Drug-Protein Interaction Analysis Example")
    print("="*50)
    
    # Run main example
    main()
    
    print("\n" + "="*50)
    print("Step-by-step example:")
    print("="*50)
    
    # Run step-by-step example
    # example_step_by_step()  # Uncomment to run
