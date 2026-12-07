#!/usr/bin/env python
"""Evaluation only: reads benchmark labels after predictions have been saved."""
import runpy
from pathlib import Path
if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parents[1]/"hpc/score_benchmarks.py"), run_name="__main__")
