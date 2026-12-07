#!/usr/bin/env python
"""Combine saved, input-compatible algorithms with equal-weight raw ACAT; no labels."""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd
from corgi import combine
from corgi.selection import select_for_data, validate_input_paths

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("lists", type=Path, help="Folder containing GRN_<method>.csv files")
    p.add_argument("--expression", required=True, type=Path)
    p.add_argument("--time-series", type=Path)
    p.add_argument("--knockouts", type=Path)
    p.add_argument("--regulators", type=Path)
    p.add_argument("--directed", action="store_true", help="Score ordered pairs even without a TF list")
    p.add_argument("-o", "--output", required=True, type=Path)
    a = p.parse_args()
    manifest = a.output.with_suffix(".members.json")
    if a.output.exists() or manifest.exists():
        p.error("Output already exists; choose a new output path")
    validate_input_paths(time_series=a.time_series, knockouts=a.knockouts)
    genes = pd.read_csv(a.expression, index_col=0).index.astype(str).tolist()
    if len(genes) != len(set(genes)):
        p.error("Expression gene IDs must be unique")
    files = {f.stem[4:]: f for f in sorted(a.lists.glob("GRN_*.csv"))}
    keep, excluded = select_for_data(sorted(files), time_series=a.time_series is not None,
        knockouts=a.knockouts is not None, cache_dir=a.lists)
    if len(keep) < 2:
        p.error("Need at least two compatible saved algorithms")
    digests = {name: hashlib.sha256(files[name].read_bytes()).hexdigest() for name in keep}
    edges = combine({name: files[name] for name in keep}, genes=genes,
        regulators=a.regulators, directed=a.directed or a.regulators is not None,
        gcn=False, method="acat")
    a.output.parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(a.output, index=False)
    manifest.write_text(json.dumps(dict(method="filtered raw ACAT", gcn=False,
        selection_basis="input compatibility only; no gold standard", members=keep,
        excluded=excluded, member_sha256=digests, expression_sha256=hashlib.sha256(a.expression.read_bytes()).hexdigest(),
        directed=a.directed or a.regulators is not None,
        output_sha256=hashlib.sha256(a.output.read_bytes()).hexdigest()), indent=2)+"\n")
    print(f"Combined {len(keep)} algorithms: {a.output}")

if __name__ == "__main__":
    main()
