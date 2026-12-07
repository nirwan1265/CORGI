import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from corgi import combine

ROOT = Path(__file__).resolve().parents[1]

def test_filtered_combination_entrypoint_preserves_direction_and_records_members(tmp_path):
    genes = ["a", "b", "c"]
    expr = tmp_path / "expression.csv"
    pd.DataFrame(np.eye(3), index=genes).to_csv(expr)
    lists = tmp_path / "lists"; lists.mkdir()
    for name, rows in {
        "PEARSON": "a,b,0.9\nb,a,0.9\na,c,0.1\nc,a,0.1\n",
        "GENIE3_ET": "a,b,0.7\nb,a,0.2\na,c,0.5\n",
        "DYNGENIE3": "a,c,1\n"}.items():
        (lists / f"GRN_{name}.csv").write_text(rows)
    output = tmp_path / "acat.csv"
    command = [sys.executable, str(ROOT / "scripts/02_combine_acat.py"), str(lists),
               "--expression", str(expr), "--directed", "-o", str(output)]
    env = {**os.environ, "PYTHONPATH": str(ROOT)}
    subprocess.run(command, check=True, env=env, capture_output=True)
    manifest = json.loads(output.with_suffix(".members.json").read_text())
    assert manifest["members"] == ["GENIE3_ET", "PEARSON"]
    assert "DYNGENIE3" in manifest["excluded"]
    assert manifest["gcn"] is False and manifest["directed"] is True
    expected = combine({name: lists/f"GRN_{name}.csv" for name in manifest["members"]},
                       genes=genes, gcn=False, method="acat", directed=True)
    pd.testing.assert_frame_equal(pd.read_csv(output), expected, check_dtype=False)
    result = subprocess.run(command, env=env, capture_output=True, text=True)
    assert result.returncode != 0 and "already exists" in result.stderr
