#!/usr/bin/env python3
"""Legacy ROSE_geneMapper.py entry point (deprecated; see `rose --help`)."""
import os
import sys

try:
    from rose import compat
except ImportError:  # running from a source checkout
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "python"))
    from rose import compat

if __name__ == "__main__":
    sys.exit(compat.gene_mapper())
