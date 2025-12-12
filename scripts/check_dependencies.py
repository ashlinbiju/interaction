"""
Check Dependencies for Drug-Protein Interaction Project
Verifies that all required packages and optional software are available
"""

import sys
import subprocess
import importlib
from pathlib import Path

def check_python_version():
    """Check Python version"""
    version = sys.version_info
    print(f"Python version: {version.major}.{version.minor}.{version.micro}")
    
    if version.major == 3 and version.minor >= 8:
        print("✅ Python version is compatible")
        return True
    else:
        print("❌ Python 3.8+ required")
        return False

def check_python_package(package_name, import_name=None):
    """Check if a Python package is installed"""
    if import_name is None:
        import_name = package_name
    
    try:
        module = importlib.import_module(import_name)
        version = getattr(module, '__version__', 'unknown')
        print(f"✅ {package_name}: {version}")
        return True
    except ImportError:
        print(f"❌ {package_name}: Not installed")
        return False

def check_external_software(command, name):
    """Check if external software is available"""
    try:
        result = subprocess.run([command, '--help'], 
                              capture_output=True, text=True, timeout=5)
        if result.returncode == 0:
            print(f"✅ {name}: Available")
            return True
        else:
            print(f"❌ {name}: Not working properly")
            return False
    except (subprocess.TimeoutExpired, FileNotFoundError):
        print(f"❌ {name}: Not found")
        return False

def main():
    """Main dependency check function"""
    print("🔍 Drug-Protein Interaction Dependency Checker")
    print("=" * 50)
    
    # Check Python version
    print("\n📋 Python Version:")
    python_ok = check_python_version()
    
    # Check required Python packages
    print("\n📦 Required Python Packages:")
    required_packages = [
        ('numpy', 'numpy'),
        ('scipy', 'scipy'),
        ('pandas', 'pandas'),
        ('matplotlib', 'matplotlib'),
        ('seaborn', 'seaborn'),
        ('scikit-learn', 'sklearn'),
        ('biopython', 'Bio'),
        ('rdkit', 'rdkit'),
    ]
    
    required_ok = 0
    for package, import_name in required_packages:
        if check_python_package(package, import_name):
            required_ok += 1
    
    # Check optional Python packages
    print("\n📦 Optional Python Packages:")
    optional_packages = [
        ('pymol-open-source', 'pymol'),
        ('requests', 'requests'),
    ]
    
    optional_ok = 0
    for package, import_name in optional_packages:
        if check_python_package(package, import_name):
            optional_ok += 1
    
    # Check external software
    print("\n🛠️ External Software:")
    external_software = [
        ('vina', 'AutoDock Vina'),
        ('obabel', 'Open Babel'),
        ('pymol', 'PyMOL'),
        ('chimerax', 'ChimeraX'),
    ]
    
    external_ok = 0
    for command, name in external_software:
        if check_external_software(command, name):
            external_ok += 1
    
    # Check sample data
    print("\n📁 Sample Data:")
    project_root = Path(__file__).parent.parent
    data_dir = project_root / "examples" / "data"
    
    protein_file = data_dir / "example_protein.pdb"
    ligand_file = data_dir / "example_ligand.sdf"
    
    data_ok = 0
    if protein_file.exists():
        print(f"✅ Protein file: {protein_file.name}")
        data_ok += 1
    else:
        print(f"❌ Protein file: {protein_file.name} not found")
    
    if ligand_file.exists():
        print(f"✅ Ligand file: {ligand_file.name}")
        data_ok += 1
    else:
        print(f"❌ Ligand file: {ligand_file.name} not found")
    
    # Summary
    print("\n" + "=" * 50)
    print("📊 SUMMARY:")
    print(f"Python: {'✅' if python_ok else '❌'}")
    print(f"Required packages: {required_ok}/{len(required_packages)} ({'✅' if required_ok == len(required_packages) else '❌'})")
    print(f"Optional packages: {optional_ok}/{len(optional_packages)}")
    print(f"External software: {external_ok}/{len(external_software)}")
    print(f"Sample data: {data_ok}/2 ({'✅' if data_ok == 2 else '❌'})")
    
    # Recommendations
    print("\n💡 RECOMMENDATIONS:")
    
    if not python_ok:
        print("- Install Python 3.8 or higher")
    
    if required_ok < len(required_packages):
        print("- Install missing packages: pip install -r requirements.txt")
    
    if data_ok < 2:
        print("- Download sample data: python scripts/download_sample_data.py")
    
    if external_ok == 0:
        print("- Consider installing AutoDock Vina for full functionality")
        print("- Install PyMOL for visualization: pip install pymol-open-source")
    
    # Can run assessment
    can_run_basic = python_ok and required_ok >= 6  # Core packages
    can_run_full = can_run_basic and data_ok == 2
    
    print(f"\n🚀 CAN RUN PROJECT:")
    print(f"Basic functionality: {'✅ YES' if can_run_basic else '❌ NO'}")
    print(f"Full workflow: {'✅ YES' if can_run_full else '❌ NO'}")
    
    if can_run_full:
        print("\n🎉 Everything looks good! You can run:")
        print("   python examples/example_usage.py")
    elif can_run_basic:
        print("\n⚠️  You can run basic functionality, but need sample data:")
        print("   python scripts/download_sample_data.py")
    else:
        print("\n❌ Please install missing dependencies first:")
        print("   pip install -r requirements.txt")

if __name__ == "__main__":
    main()
