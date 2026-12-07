# Installation

Use Python 3.11 for the tested environment. From the repository root:

```bash
python -m pip install -e ".[inference,analysis]"
corgi list
python examples/quickstart.py
```

`inference` adds inferelator/xgboost; `analysis` adds workbook/figure tools. R methods require R and their packages. For a new environment, `hpc/environment.yml` and `hpc/install_r_extras.R` retain the tested setup recipe. Create/activate it explicitly before jobs; the study submission scripts do not activate environments.

```bash
# Only when creating a NEW environment:
conda env create -f hpc/environment.yml
conda activate corgi
python -m pip install -e ".[inference,analysis,dev]"
Rscript hpc/install_r_extras.R
```

For dynGENIE3, install its upstream source separately and set `DYNGENIE3_PATH` to the directory containing `dynGENIE3.py`; similarly set `SWING_PATH` if using SWING. Optional container methods require their upstream images and runtime. `corgi plan --all` lists availability; no single install guarantees all 48 registered variants are runnable.

```bash
python -m pip install -e ".[dev,analysis]"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LOKY_MAX_CPU_COUNT=1 python -m pytest -q
python -m build
```

The wheel contains package code and adapters, not the study data or result archives. Run reproduction scripts from a repository checkout. Package naming: pip distribution `corgi-grn`, Python import `corgi`, command `corgi`.
