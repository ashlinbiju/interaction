# Drug-Protein Interaction and Visualization

A comprehensive tool for predicting and visualizing drug-protein interactions using automated molecular docking with dynamic pocket detection.

## 🚀 Key Innovation

**Dynamic Pocket Detection + Auto Grid Box Estimation**

Solves the major problem where users don't know where to center the grid box for AutoDock Vina. Our system uses intelligent ML-based and geometry-based pocket detection to automatically:

- 🎯 **Predict binding pocket locations**
- 📏 **Estimate optimal grid box sizes**
- 🔍 **Visually highlight predicted pockets**
- ⚡ **Automate the entire docking workflow**

## ✨ Features

- **🔬 Dynamic Pocket Detection**: Multiple algorithms (geometry-based, fpocket integration, hybrid)
- **🎯 Auto Grid Box Estimation**: Intelligent grid box parameter calculation for AutoDock Vina
- **⚗️ Molecular Docking**: Integrated AutoDock Vina with automated preparation
- **📊 Advanced Visualization**: PyMOL and ChimeraX integration with publication-ready outputs
- **🔄 Complete Automation**: End-to-end pipeline from PDB input to analysis reports
- **📈 Analysis & Reporting**: Comprehensive binding affinity analysis and druggability scoring

## 🛠️ Requirements

### Core Dependencies
- Python 3.8+
- NumPy, SciPy, pandas
- BioPython
- RDKit
- scikit-learn
- matplotlib, seaborn

### External Software (Optional but Recommended)
- **AutoDock Vina** - For molecular docking
- **PyMOL** - For molecular visualization
- **ChimeraX** - Alternative visualization tool
- **fpocket** - Advanced pocket detection
- **Open Babel** - File format conversion

## 📦 Installation

1. **Clone the repository:**
```bash
git clone <repository-url>
cd drug-protein-interaction
```

2. **Install Python dependencies:**
```bash
pip install -r requirements.txt
```

3. **Install external software (optional):**
   - [AutoDock Vina](http://vina.scripps.edu/)
   - [PyMOL](https://pymol.org/)
   - [ChimeraX](https://www.cgl.ucsf.edu/chimerax/)
   - [fpocket](https://github.com/Discngine/fpocket)

## 🚀 Quick Start

### Simple Usage

```python
from src.drug_protein_docking import DrugProteinDocking

# Initialize the docking system
with DrugProteinDocking() as docking:
    # Load your files
    docking.load_protein("your_protein.pdb")
    docking.load_ligand("your_ligand.sdf")
    
    # Run complete automated workflow
    results = docking.dock_with_auto_detection()
    
    # Results include:
    # - Detected pockets
    # - Docking results for each pocket
    # - Binding affinity analysis
    # - PyMOL/ChimeraX visualizations
    # - HTML analysis report
```

### Advanced Usage

```python
# Step-by-step workflow with custom parameters
with DrugProteinDocking(
    pocket_method='geometry',  # or 'fpocket', 'hybrid'
    visualization_tool='both'   # 'pymol', 'chimera', or 'both'
) as docking:
    
    # Load structures
    docking.load_protein("protein.pdb")
    docking.load_ligand("ligand.sdf")
    
    # Step 1: Detect binding pockets
    pockets = docking.detect_binding_pockets(min_volume=200.0)
    print(f"Found {len(pockets)} potential binding pockets")
    
    # Step 2: Dock to top pockets
    docking_results = docking.dock_ligand_to_pockets(
        top_n_pockets=3,
        exhaustiveness=16  # Higher for better results
    )
    
    # Step 3: Analyze results
    analysis = docking.analyze_results()
    best_pocket = analysis['recommended_pocket']
    best_affinity = analysis['best_affinity']
    
    print(f"Best binding: Pocket {best_pocket} with {best_affinity:.2f} kcal/mol")
    
    # Step 4: Create visualizations
    viz_files = docking.create_visualizations()
    
    # Step 5: Export everything
    docking.export_results("output_directory")
```

## 📁 Project Structure

```
drug-protein-interaction/
├── src/                           # Main source code
│   ├── pocket_detection/          # Pocket detection algorithms
│   │   ├── pocket_detector.py     # Main detector interface
│   │   ├── geometry_based.py      # Geometry-based methods
│   │   └── fpocket_wrapper.py     # fpocket integration
│   ├── docking/                   # Molecular docking
│   │   ├── vina_docking.py        # AutoDock Vina interface
│   │   ├── grid_box_estimator.py  # Grid box estimation
│   │   └── ligand_preparation.py  # Ligand file preparation
│   ├── visualization/             # Visualization tools
│   │   ├── pymol_visualizer.py    # PyMOL integration
│   │   ├── chimera_visualizer.py  # ChimeraX integration
│   │   └── visualization_utils.py # Plotting utilities
│   ├── utils/                     # Utility functions
│   └── drug_protein_docking.py    # Main interface
├── examples/                      # Usage examples
│   ├── example_usage.py          # Complete workflow example
│   └── data/                     # Example data files
├── tests/                        # Unit tests
├── requirements.txt              # Python dependencies
└── README.md                     # This file
```

## 🔬 Algorithms & Methods

### Pocket Detection
1. **Geometry-Based Detection**
   - 3D grid-based cavity analysis
   - Alpha sphere method
   - Convex hull analysis
   - DBSCAN clustering for pocket identification

2. **fpocket Integration**
   - Wrapper for fpocket software
   - Advanced Voronoi-based detection
   - Druggability scoring

3. **Hybrid Approach**
   - Combines multiple methods
   - Consensus pocket identification
   - Enhanced accuracy

### Grid Box Estimation
- Automatic center point calculation
- Optimal size estimation with padding
- Vina parameter validation
- Ligand flexibility consideration

### Visualization Features
- **PyMOL Integration**
  - Automated script generation
  - Multiple binding modes display
  - Pocket highlighting
  - High-quality image export

- **ChimeraX Support**
  - Surface visualization
  - Animation creation
  - Publication-ready outputs

## 📊 Output & Results

The system generates comprehensive results including:

1. **Detected Pockets**
   - Coordinates and dimensions
   - Volume and druggability scores
   - Surrounding residues

2. **Docking Results**
   - Binding affinities for each pocket
   - Multiple binding modes
   - RMSD values

3. **Analysis Reports**
   - Best binding recommendations
   - Statistical analysis
   - Drug-likeness assessment

4. **Visualizations**
   - PyMOL/ChimeraX session files
   - High-resolution images
   - Interactive HTML reports
   - Binding affinity plots

## 🧪 Example Applications

- **Drug Discovery**: Screen compounds against protein targets
- **Lead Optimization**: Analyze binding modes and selectivity
- **Academic Research**: Study protein-ligand interactions
- **Structural Biology**: Identify and characterize binding sites

## 🤝 Contributing

Contributions are welcome! Please feel free to submit issues, feature requests, or pull requests.

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.

## 🙏 Acknowledgments

- AutoDock Vina team for the docking software
- PyMOL and ChimeraX teams for visualization tools
- fpocket developers for pocket detection algorithms
- RDKit and BioPython communities

## 📞 Support

For questions, issues, or feature requests, please open an issue on GitHub or contact the development team.

---

**Ready to revolutionize your drug-protein interaction studies? Get started today!** 🚀
