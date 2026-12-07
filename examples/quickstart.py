"""Small expression-only example; no GCN and no reference edges."""
from pathlib import Path
import numpy as np
import pandas as pd
from corgi import run_algorithms, combine

out = Path("runs/quickstart")
expression = pd.DataFrame(np.random.default_rng(2026).normal(size=(12, 30)),
                          index=[f"G{i}" for i in range(12)])
networks = run_algorithms(expression, methods="PEARSON,GENIE3_ET", output_dir=out,
                          genie3_ntrees=20)
edges = combine(networks, method="acat", gcn=False)
edges.to_csv(out / "filtered_raw_acat.csv", index=False)
print(edges.head(10).to_string(index=False))
