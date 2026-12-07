# Included data

Only essential input files are retained; source papers, duplicate archives and generated networks are excluded. Source file hashes are recorded in `docs/migration_manifest.json` and in the two study provenance files.

| Folder | Contents | Use |
| --- | --- | --- |
| `benchmarks/` | Five DREAM4 MF100, five DREAM4 TS10 and three DREAM5 prepared datasets | Expression, metadata, trajectory inputs where available, TF candidate lists, and evaluation-only gold files |
| `COVID19_data/` | 1,682-gene expression matrix, DEG list and public study metadata/QC workbook | COVID-positive day 0/3/7 workflow |
| `Corruzi_2018_raw_counts_DEG/` | Root/shoot raw counts and published supplement | Nitrogen-supply workflow; only DEG sheets S1/S2 are read by inference |

DREAM sources: Marbach et al. (2010), PNAS 107:6286; Prill et al. (2010), PLoS ONE 5:e9202; Marbach et al. (2012), Nature Methods 9:796. The five historical DREAM4 TS100 tuning datasets are not included in the 13-dataset benchmark.

COVID provenance and exact expression-to-public-data mapping are in [the workflow](../experiments/covid_positive_longitudinal_2026-12/README.md) and its `input_provenance.json`/`gene_mapping.csv`. Nitrogen inputs are from [Varala et al. (2018)](https://doi.org/10.1073/pnas.1721487115); see [the workflow](../experiments/arabidopsis_nitrogen_2018/README.md).

Benchmark gold files and other published regulatory information are for evaluation/literature review only. They must not enter inference, algorithm selection, training or tuning. The source datasets retain their original attribution and terms; CORGI’s MIT license applies to its software, not a relicensing of the datasets.
