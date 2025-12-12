"""
Download Sample Data for Drug-Protein Interaction Project
Downloads HIV-1 Protease (1HSG) and Ritonavir for testing
"""

import os
import requests
import sys
from pathlib import Path

def download_file(url, filepath):
    """Download file from URL"""
    try:
        print(f"Downloading {filepath.name}...")
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        
        # Create directory if it doesn't exist
        filepath.parent.mkdir(parents=True, exist_ok=True)
        
        with open(filepath, 'wb') as f:
            f.write(response.content)
        
        print(f"✅ Downloaded {filepath.name} ({len(response.content)} bytes)")
        return True
        
    except Exception as e:
        print(f"❌ Failed to download {filepath.name}: {e}")
        return False

def create_sample_ligand_sdf():
    """Create a sample ligand SDF file (simplified Ritonavir structure)"""
    sdf_content = """
  Mrv2014 01011700002D          

 37 40  0  0  0  0            999 V2000
   -2.1434    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.8579    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.8579   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1434   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.4289    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.4289    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7144   -0.4125    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4289    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    2.1434   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8579    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.5724   -0.4125    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.8579    0.8250    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.4289    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7144    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.5724    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -4.2868    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.0013    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -5.7158    0.8250    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
   -6.4303    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.1447    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.8592    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.5737    0.8250    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0
   -9.2882    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.5737    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -8.5737    1.6500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -5.7158    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -6.4303   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.1447    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -7.8592   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -8.5737   -0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -9.2882   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  -10.0027   -0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  -10.7172   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  2  0  0  0  0
  3  4  1  0  0  0  0
  4  5  2  0  0  0  0
  5  6  1  0  0  0  0
  6  1  2  0  0  0  0
  5  7  1  0  0  0  0
  7  8  1  0  0  0  0
  8  9  1  0  0  0  0
  9 10  1  0  0  0  0
 10 11  1  0  0  0  0
 11 12  1  0  0  0  0
 12 13  1  0  0  0  0
 12 14  2  0  0  0  0
 10 15  1  0  0  0  0
 15 16  1  0  0  0  0
 16 17  1  0  0  0  0
 17 18  1  0  0  0  0
 18  6  1  0  0  0  0
  8 17  1  0  0  0  0
  2 19  1  0  0  0  0
 19 20  1  0  0  0  0
 20 21  1  0  0  0  0
 21 22  1  0  0  0  0
 22 23  1  0  0  0  0
 23 24  1  0  0  0  0
 24 25  1  0  0  0  0
 25 26  1  0  0  0  0
 26 27  1  0  0  0  0
 26 28  2  0  0  0  0
 26 29  2  0  0  0  0
 22 30  1  0  0  0  0
 30 31  1  0  0  0  0
 31 32  1  0  0  0  0
 32 33  1  0  0  0  0
 33 34  1  0  0  0  0
 34 35  1  0  0  0  0
 35 36  1  0  0  0  0
 36 37  1  0  0  0  0
 24 32  1  0  0  0  0
M  END
$$$$
"""
    return sdf_content.strip()

def main():
    """Main function to download sample data"""
    print("🧬 Drug-Protein Interaction Sample Data Downloader")
    print("=" * 50)
    
    # Get project root directory
    script_dir = Path(__file__).parent
    project_root = script_dir.parent
    data_dir = project_root / "examples" / "data"
    
    # Create data directory
    data_dir.mkdir(parents=True, exist_ok=True)
    
    success_count = 0
    
    # Download HIV-1 Protease (1HSG)
    protein_url = "https://files.rcsb.org/download/1HSG.pdb"
    protein_file = data_dir / "example_protein.pdb"
    
    if download_file(protein_url, protein_file):
        success_count += 1
    
    # Create sample ligand SDF file
    print("Creating sample ligand file...")
    ligand_file = data_dir / "example_ligand.sdf"
    try:
        with open(ligand_file, 'w') as f:
            f.write(create_sample_ligand_sdf())
        print(f"✅ Created {ligand_file.name}")
        success_count += 1
    except Exception as e:
        print(f"❌ Failed to create ligand file: {e}")
    
    # Summary
    print("\n" + "=" * 50)
    if success_count == 2:
        print("🎉 SUCCESS! Sample data downloaded successfully!")
        print(f"📁 Files saved to: {data_dir}")
        print("\nNext steps:")
        print("1. Run: python examples/example_usage.py")
        print("2. Check results in the 'results' directory")
        print("3. Open HTML report for detailed analysis")
    else:
        print(f"⚠️  Partial success: {success_count}/2 files downloaded")
        print("\nYou can manually download missing files:")
        print("- Protein: https://www.rcsb.org/structure/1HSG")
        print("- Ligand: https://pubchem.ncbi.nlm.nih.gov/compound/392622")
    
    return success_count == 2

if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n❌ Download cancelled by user")
        sys.exit(1)
    except Exception as e:
        print(f"\n❌ Unexpected error: {e}")
        sys.exit(1)
