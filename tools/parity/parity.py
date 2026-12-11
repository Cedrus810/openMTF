"""Entry point of the unified parity engine: python3 -I tools/parity/parity.py list|run ...

(python3 -I ignores PYTHONPATH and the current directory, so this script puts its own directory on sys.path.)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from openmtf_parity.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
