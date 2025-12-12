"""
File Utilities
Common file operations and utilities
"""

import os
import shutil
import tempfile
from typing import List, Optional
import logging

class FileUtils:
    """
    Utility class for file operations
    """
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def copy_file(self, source: str, destination: str) -> bool:
        """
        Copy file from source to destination
        
        Args:
            source: Source file path
            destination: Destination file path
            
        Returns:
            Success status
        """
        try:
            # Create destination directory if it doesn't exist
            dest_dir = os.path.dirname(destination)
            if dest_dir:
                os.makedirs(dest_dir, exist_ok=True)
            
            shutil.copy2(source, destination)
            self.logger.info(f"File copied: {source} -> {destination}")
            return True
            
        except Exception as e:
            self.logger.error(f"Failed to copy file: {e}")
            return False
    
    def copy_directory(self, source: str, destination: str) -> bool:
        """
        Copy entire directory
        
        Args:
            source: Source directory path
            destination: Destination directory path
            
        Returns:
            Success status
        """
        try:
            if os.path.exists(destination):
                shutil.rmtree(destination)
            
            shutil.copytree(source, destination)
            self.logger.info(f"Directory copied: {source} -> {destination}")
            return True
            
        except Exception as e:
            self.logger.error(f"Failed to copy directory: {e}")
            return False
    
    def create_temp_file(self, suffix: str = '', prefix: str = 'tmp') -> str:
        """
        Create temporary file
        
        Args:
            suffix: File suffix
            prefix: File prefix
            
        Returns:
            Path to temporary file
        """
        fd, temp_path = tempfile.mkstemp(suffix=suffix, prefix=prefix)
        os.close(fd)
        return temp_path
    
    def create_temp_directory(self, prefix: str = 'tmp') -> str:
        """
        Create temporary directory
        
        Args:
            prefix: Directory prefix
            
        Returns:
            Path to temporary directory
        """
        return tempfile.mkdtemp(prefix=prefix)
    
    def ensure_directory(self, directory: str) -> bool:
        """
        Ensure directory exists
        
        Args:
            directory: Directory path
            
        Returns:
            Success status
        """
        try:
            os.makedirs(directory, exist_ok=True)
            return True
        except Exception as e:
            self.logger.error(f"Failed to create directory {directory}: {e}")
            return False
    
    def get_file_extension(self, file_path: str) -> str:
        """
        Get file extension
        
        Args:
            file_path: Path to file
            
        Returns:
            File extension (without dot)
        """
        return os.path.splitext(file_path)[1].lower().lstrip('.')
    
    def list_files_with_extension(self, directory: str, extension: str) -> List[str]:
        """
        List files with specific extension
        
        Args:
            directory: Directory to search
            extension: File extension (without dot)
            
        Returns:
            List of file paths
        """
        files = []
        
        if not os.path.exists(directory):
            return files
        
        for file in os.listdir(directory):
            if file.lower().endswith(f'.{extension.lower()}'):
                files.append(os.path.join(directory, file))
        
        return files
    
    def get_file_size(self, file_path: str) -> int:
        """
        Get file size in bytes
        
        Args:
            file_path: Path to file
            
        Returns:
            File size in bytes
        """
        try:
            return os.path.getsize(file_path)
        except:
            return 0
    
    def clean_filename(self, filename: str) -> str:
        """
        Clean filename by removing invalid characters
        
        Args:
            filename: Original filename
            
        Returns:
            Cleaned filename
        """
        # Remove invalid characters
        invalid_chars = '<>:"/\\|?*'
        for char in invalid_chars:
            filename = filename.replace(char, '_')
        
        # Remove leading/trailing spaces and dots
        filename = filename.strip(' .')
        
        return filename
