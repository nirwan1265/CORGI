# Benchmark interpretation

Filtered raw ACAT is the recommended combination. It has the lowest AUPR rank sum (59) among the 29 methods in the current common-coverage comparison. This is descriptive, not a demonstrated universal or statistically significant advantage.

- Five DREAM4 multifactorial 100-gene networks, five DREAM4 time-series 10-gene networks and three DREAM5 networks each receive one contribution. DREAM4 therefore dominates the aggregate.
- PORTIA exceeds filtered raw ACAT in AUPR on all three DREAM5 networks. Filtered ACAT does not beat the best eligible individual algorithm on any of the 13 datasets.
- Time-series specialists without results on all 13 datasets are absent from the common-coverage rank sum. Full individual results, including specialists, remain in the CSVs below.
- Filtering improved AUPR on eight datasets and decreased it on five; small changes do not establish meaningful superiority.
- These datasets were examined during development. They are not a fresh blind validation set. No statistical superiority or equivalence has been established.
- AUPR is average precision over continuous scores, without binarizing predictions. DREAM4 uses undirected pairs; DREAM5 uses directed TF-to-target pairs with explicit labels only. Missing DREAM5 labels are not counted as negatives.

The [main table](../README.md#results) retains all 13 individual datasets, AUPR/AUROC and bold best values among the displayed methods. The [all-individual score table](../results/benchmarks/filtered_raw_acat/results.csv) includes the complete eligible comparisons. The [29-method ranks](../results/benchmarks/filtered_gcn_acat/ranks.csv) and [rank sums](../results/benchmarks/filtered_gcn_acat/rank_sums.csv) support the figure.

No labels are used to choose algorithms, train reconstruction models or calculate combination weights. Family weighting was a separate comparison and is not the recommendation. [Family-weighting results](../results/benchmarks/family_weighted_acat/TABLES.md)

Rebuild the public table and rank figure from the frozen CSVs with `python scripts/04_refresh_benchmark_table.py`. It verifies the original result hashes and recalculates the rank sums before writing. A new inference run with different available algorithms is not automatically a reproduction of the historical matched-member benchmark.
