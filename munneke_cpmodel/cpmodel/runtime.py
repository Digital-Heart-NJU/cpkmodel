"""Runtime configuration; call before importing NumPy/Numba/Matplotlib.

All caches and temporary files live under this project's runs/runtime.
"""
from pathlib import Path
import os
import sys
ROOT = Path(__file__).resolve().parents[1]


def configure_runtime_directories():
    """Create temporary/cache directories under this project's runs/runtime and set environment."""
    for key, name in [('TEMP', 'tmp'),
        ('TMP', 'tmp'),
        ('MPLCONFIGDIR', 'matplotlib'),
        ('NUMBA_CACHE_DIR', 'numba'),
        ('PYTHONPYCACHEPREFIX', 'pycache'),
        ('PIP_CACHE_DIR', 'pip')]:
        path = ROOT / 'runs/runtime' / name
        path.mkdir(parents=True, exist_ok=True)
        os.environ[key] = str(path)
    sys.pycache_prefix = os.environ['PYTHONPYCACHEPREFIX']
    return ROOT
# Compatibility aliases; active code uses the descriptive names above.
configure = configure_runtime_directories
