# Numbered workflows

Run from the repository root with your environment already active and CORGI installed. No script activates conda. No inference or combination step reads reference regulatory edges.

| Script | Purpose |
| --- | --- |
| `01_infer.py` | Run compatible individual algorithms; no fusion or GCN |
| `02_combine_acat.py` | Filter saved members by input requirements, then equal-weight raw ACAT |
| `03_score_benchmarks.py` | Separate benchmark evaluation, the only stage here that reads gold standards |
| `04_refresh_benchmark_table.py` | Verify frozen metric hashes; refresh the README table and rank figure |
| `05_covid.py` | Fixed positive longitudinal cohort: prepare/status/run/combine |
| `06_arabidopsis.py` | Fixed root/shoot workflow: prepare/status/run/combine |
| `07_compare_portia_modules.py` | Audit frozen PORTIA top-100 overlap and exact ranks for the highlighted modules |
| `08_export_top200_networks.py` | Verify frozen root/shoot ranks and export top-200 directed GraphML/CSV networks without Cytoscape |

## New dataset

```bash
python scripts/01_infer.py expression.csv -a fast -o runs/example
python scripts/02_combine_acat.py runs/example/lists \
  --expression expression.csv -o runs/example/filtered_raw_acat.csv
```

Supply `--time-series trajectories.csv` to both stages when appropriate. Supply `--regulators tf_ids.txt` to both stages to restrict candidate regulator rows. Use `--directed` at combination for ordered predictions without a TF list; the default without either is undirected. Do not concatenate separate patients/conditions into a fictitious single trajectory. Combination records retained/excluded members and source hashes beside the output. This workflow uses the algorithms available locally; compare membership manifests before calling runs equivalent.

## Benchmark example

```bash
python scripts/01_infer.py data/benchmarks/dream4_mf100_1/expression.csv \
  -a fast -o runs/benchmarks/dream4_mf100_1
python scripts/02_combine_acat.py runs/benchmarks/dream4_mf100_1/lists \
  --expression data/benchmarks/dream4_mf100_1/expression.csv \
  -o runs/benchmarks/dream4_mf100_1/fused_edges.csv
# Freeze all intended predictions before this separate scoring step:
python scripts/03_score_benchmarks.py --bench data/benchmarks \
  --results runs/benchmarks --dataset dream4_mf100_1
python scripts/04_refresh_benchmark_table.py
```

Script 04 uses published frozen results, not the newly scored example. Historical protocols and members are in `results/benchmarks/`; their large prediction archives are intentionally not bundled.

## COVID: one Slurm job per algorithm, then ACAT

Set `DYNGENIE3_PATH` to your installed `dynGENIE3_python` directory first.

```bash
python scripts/05_covid.py prepare
bash experiments/covid_positive_longitudinal_2026-12/submit.sh \
  --partition=compute --account=maize_cpu
python scripts/05_covid.py status
# After all 21 methods report success:
sbatch --partition=compute --account=maize_cpu \
  experiments/covid_positive_longitudinal_2026-12/combine.sbatch
```

## Nitrogen: one Slurm job per tissue/algorithm, then ACAT

```bash
python scripts/06_arabidopsis.py prepare
bash experiments/arabidopsis_nitrogen_2018/submit.sh \
  --partition=compute --account=maize_cpu
python scripts/06_arabidopsis.py status
# After all 42 tasks report success:
bash experiments/arabidopsis_nitrogen_2018/submit_combine.sh \
  --partition=compute --account=maize_cpu
```

Change partition/account to match your cluster. These scripts use the active environment inherited by Slurm. Outputs go to ignored `experiments/<study>/artifacts/` folders. Review status before combination; failed algorithms are not silently replaced. Preparation verifies the supplied source hashes and does not run algorithms.

After new study runs, the retained `publish_results.py` (COVID) and `analyze_results.py` (Arabidopsis) rebuild support/rank tables from frozen outputs. Cytoscape render scripts need Cytoscape running with its REST interface. The combined root/shoot schematic can be regenerated with `python experiments/arabidopsis_nitrogen_2018/render_combined_module.py`.

## Frozen PORTIA comparison

The full prediction files remain outside Git. Supply the outputs from the original frozen study runs; the script verifies their hashes against the published manifests before calculating anything. It does not rerun inference or read regulatory labels.

```bash
python scripts/07_compare_portia_modules.py \
  --roots-portia /path/to/roots/tasks/PORTIA/lists/GRN_PORTIA.csv \
  --shoots-portia /path/to/shoots/tasks/PORTIA/lists/GRN_PORTIA.csv
python experiments/arabidopsis_nitrogen_2018/publish_readme.py
```

The comparison tables are included in the README as expandable details. The compact evidence includes both PORTIA top-100 lists and the exact ranks of all 41 displayed CORGI module edges.

## Top-200 Cytoscape exports

```bash
python scripts/08_export_top200_networks.py
python experiments/arabidopsis_nitrogen_2018/publish_readme.py
```

Import `published/shoots/top200_cytoscape.graphml` or the matching roots file from the Arabidopsis experiment with Cytoscape **File → Import → Network from File**. These exports use the frozen ranks and do not run inference or launch Cytoscape.
