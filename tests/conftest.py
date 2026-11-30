import sys
from pathlib import Path

# Test the checkout, whether or not the package is installed.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
