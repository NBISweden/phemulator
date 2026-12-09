#!/usr/bin/env python
"""Kept for compatibility: the indexer is now part of the package (``phemulator index FILE.bgen``)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from phemulator.bgen_index import index_bgen, main, write_index  # noqa: E402,F401

if __name__ == "__main__":
    main(sys.argv[1:])
