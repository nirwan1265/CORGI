#!/usr/bin/env python
"""Prepare, run, inspect or combine the fixed covid workflow; see --help."""
import runpy
from pathlib import Path
if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parents[1]/"experiments/covid_positive_longitudinal_2026-12/pipeline.py"), run_name="__main__")
