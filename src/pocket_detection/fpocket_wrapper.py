"""
FPocket wrapper for external pocket detection
Integrates with fpocket software if available
"""

import os
import subprocess
import tempfile
import shutil
from typing import List, Dict, Optional
import logging

class FPocketWrapper:
    """
    Wrapper for fpocket external software
    """
    
    def __init__(self, fpocket_path: Optional[str] = None):
        """
        Initialize fpocket wrapper
        
        Args:
            fpocket_path: Path to fpocket executable
        """
        self.fpocket_path = fpocket_path or self._find_fpocket()
        self.logger = logging.getLogger(__name__)
        
    def _find_fpocket(self) -> Optional[str]:
        """
        Try to find fpocket in system PATH
        """
        try:
            result = subprocess.run(['which', 'fpocket'], 
                                  capture_output=True, text=True)
            if result.returncode == 0:
                return result.stdout.strip()
        except:
            pass
        
        # Try common installation paths
        common_paths = [
            '/usr/local/bin/fpocket',
            '/usr/bin/fpocket',
            'C:\\Program Files\\fpocket\\fpocket.exe',
            'fpocket'  # Assume it's in PATH
        ]
        
        for path in common_paths:
            if os.path.exists(path) or shutil.which(path):
                return path
        
        return None
    
    def is_available(self) -> bool:
        """
        Check if fpocket is available
        """
        if not self.fpocket_path:
            return False
        
        try:
            result = subprocess.run([self.fpocket_path, '-h'], 
                                  capture_output=True, text=True, timeout=10)
            return result.returncode == 0
        except:
            return False
    
    def detect_pockets(self, pdb_file: str, min_volume: float = 200.0) -> List[Dict]:
        """
        Detect pockets using fpocket
        
        Args:
            pdb_file: Path to PDB file
            min_volume: Minimum pocket volume
            
        Returns:
            List of pocket dictionaries
        """
        if not self.is_available():
            raise RuntimeError("fpocket is not available")
        
        with tempfile.TemporaryDirectory() as temp_dir:
            # Copy PDB file to temp directory
            temp_pdb = os.path.join(temp_dir, 'protein.pdb')
            shutil.copy2(pdb_file, temp_pdb)
            
            # Run fpocket
            try:
                cmd = [
                    self.fpocket_path,
                    '-f', temp_pdb,
                    '-m', str(min_volume)
                ]
                
                result = subprocess.run(cmd, cwd=temp_dir, 
                                      capture_output=True, text=True, timeout=300)
                
                if result.returncode != 0:
                    self.logger.error(f"fpocket failed: {result.stderr}")
                    return []
                
                # Parse fpocket output
                return self._parse_fpocket_output(temp_dir)
                
            except subprocess.TimeoutExpired:
                self.logger.error("fpocket timed out")
                return []
            except Exception as e:
                self.logger.error(f"fpocket execution failed: {e}")
                return []
    
    def _parse_fpocket_output(self, output_dir: str) -> List[Dict]:
        """
        Parse fpocket output files
        """
        pockets = []
        
        # Look for fpocket output directory
        fpocket_dir = os.path.join(output_dir, 'protein_out')
        if not os.path.exists(fpocket_dir):
            return []
        
        # Parse pocket info file
        info_file = os.path.join(fpocket_dir, 'protein_info.txt')
        if os.path.exists(info_file):
            pockets = self._parse_info_file(info_file)
        
        # Parse individual pocket files
        pockets_dir = os.path.join(fpocket_dir, 'pockets')
        if os.path.exists(pockets_dir):
            for pocket_file in os.listdir(pockets_dir):
                if pocket_file.startswith('pocket') and pocket_file.endswith('.pdb'):
                    pocket_id = int(pocket_file.split('_')[1].split('.')[0])
                    pocket_data = self._parse_pocket_pdb(
                        os.path.join(pockets_dir, pocket_file)
                    )
                    
                    # Update existing pocket or add new one
                    for pocket in pockets:
                        if pocket.get('id') == pocket_id:
                            pocket.update(pocket_data)
                            break
                    else:
                        pocket_data['id'] = pocket_id
                        pockets.append(pocket_data)
        
        return pockets
    
    def _parse_info_file(self, info_file: str) -> List[Dict]:
        """
        Parse fpocket info file
        """
        pockets = []
        
        try:
            with open(info_file, 'r') as f:
                lines = f.readlines()
            
            current_pocket = None
            
            for line in lines:
                line = line.strip()
                
                if line.startswith('Pocket'):
                    if current_pocket:
                        pockets.append(current_pocket)
                    
                    pocket_id = int(line.split()[1].rstrip(':'))
                    current_pocket = {'id': pocket_id, 'method': 'fpocket'}
                
                elif current_pocket and ':' in line:
                    key, value = line.split(':', 1)
                    key = key.strip().lower().replace(' ', '_')
                    value = value.strip()
                    
                    # Parse numeric values
                    try:
                        if '.' in value:
                            value = float(value)
                        else:
                            value = int(value)
                    except:
                        pass
                    
                    current_pocket[key] = value
            
            if current_pocket:
                pockets.append(current_pocket)
        
        except Exception as e:
            self.logger.error(f"Failed to parse info file: {e}")
        
        return pockets
    
    def _parse_pocket_pdb(self, pocket_pdb: str) -> Dict:
        """
        Parse individual pocket PDB file to extract center and dimensions
        """
        try:
            with open(pocket_pdb, 'r') as f:
                lines = f.readlines()
            
            coords = []
            for line in lines:
                if line.startswith('ATOM') or line.startswith('HETATM'):
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coords.append([x, y, z])
            
            if coords:
                coords = np.array(coords)
                center = coords.mean(axis=0)
                min_coords = coords.min(axis=0)
                max_coords = coords.max(axis=0)
                dimensions = max_coords - min_coords
                
                return {
                    'center': center.tolist(),
                    'min_coords': min_coords.tolist(),
                    'max_coords': max_coords.tolist(),
                    'dimensions': dimensions.tolist()
                }
        
        except Exception as e:
            self.logger.error(f"Failed to parse pocket PDB: {e}")
        
        return {}
