#!/usr/bin/env python
"""Run compatible individual algorithms, without fusion or GCN training."""
import sys
from corgi.cli import main
if __name__ == "__main__":
    sys.argv = ["corgi", "run", *sys.argv[1:], "--no-fuse"]
    main()
