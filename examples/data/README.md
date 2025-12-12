# Example Data

This directory should contain example protein and ligand files for testing the drug-protein interaction system.

## Required Files

Place the following files in this directory to run the examples:

- `example_protein.pdb` - A protein structure in PDB format
- `example_ligand.sdf` - A ligand structure in SDF format

## Where to Get Example Files

### Protein Files (PDB format)
- **Protein Data Bank (PDB)**: https://www.rcsb.org/
  - Search for your protein of interest
  - Download the PDB file
  - Example: 1HSG (HIV-1 protease) is a good test case

### Ligand Files (SDF format)
- **PubChem**: https://pubchem.ncbi.nlm.nih.gov/
  - Search for your compound of interest
  - Download in SDF format
  - Example: Aspirin (CID 2244) or Caffeine (CID 2519)

- **ChEMBL**: https://www.ebi.ac.uk/chembl/
  - Database of bioactive drug-like small molecules

### Example Test Cases

1. **HIV-1 Protease + Ritonavir**
   - Protein: 1HSG from PDB
   - Ligand: Ritonavir from PubChem (CID 392622)

2. **Acetylcholinesterase + Donepezil**
   - Protein: 1EVE from PDB
   - Ligand: Donepezil from PubChem (CID 3152)

3. **Cyclooxygenase-2 + Celecoxib**
   - Protein: 1CX2 from PDB
   - Ligand: Celecoxib from PubChem (CID 2662)

## File Format Notes

- Protein files should be in PDB format (.pdb)
- Ligand files can be in SDF (.sdf), MOL (.mol), or MOL2 (.mol2) format
- Ensure files contain 3D coordinates
- Remove water molecules and other non-essential heteroatoms from protein files if needed
