# CORGI

**CORGI — Cauchy-cOmbined Relational Graph Inference** — is a framework for inferring gene regulatory networks from gene-expression data. It brings together multiple inference approaches, including correlation, mutual information, regression and tree ensembles, to produce one ranked list of candidate gene connections. The registry contains **48 methods and variants**; each analysis uses a selected subset based on the available data, runtime requirements and supported implementations.

**Our recommended workflow is filtered raw ACAT.** Each eligible algorithm independently scores candidate gene pairs. CORGI converts those scores into within-algorithm ranks and combines the rank-derived values using **ACAT, a Cauchy-based combination**, with equal weight for each selected algorithm. The resulting network prioritizes edges using evidence from multiple methods. ACAT scores express relative support; they are not calibrated probabilities of regulation, and agreement among related algorithms is not independent biological confirmation.

Across the **13 DREAM4 and DREAM5 datasets** below, filtered raw ACAT has the lowest overall AUPR rank sum among the methods in this comparison, although it does not win every dataset. Known regulatory edges are reserved for benchmark evaluation, not algorithm selection or combination weights. **GCN reconstruction remains an optional comparison.** We also apply filtered raw ACAT to COVID-positive longitudinal expression data and Arabidopsis nitrogen-response data, analysing roots and shoots separately.

[Install and use](#installation-and-use) · [Reproduce results](scripts/README.md) · [Data](data/README.md)

## Installation and use

```bash
git clone https://github.com/nirwan1265/CORGI.git
cd CORGI
python -m pip install -e ".[inference,analysis]"
```

The distribution name is **corgi-grn**; import it as `corgi`. This installs from the repository, not a published PyPI release. Python algorithms work without R; R and container algorithms need their separate runtimes. See [installation](docs/INSTALLATION.md).

```python
from corgi import run_algorithms, combine

networks = run_algorithms("expression.csv", methods="fast", output_dir="runs/example")
edges = combine(networks, method="acat", gcn=False)
edges.to_csv("runs/example/filtered_raw_acat.csv", index=False)
```

Expression CSVs have genes in rows, samples in columns and gene IDs in the first column. Supply `time_series=` for algorithms requiring ordered trajectories and `regulators=` for a TF candidate list. Input compatibility is checked without using reference edges. The explicit `gcn=False` selects the recommended raw workflow; legacy model APIs retain their GCN behavior for reproducibility. Output scores rank candidate pairs and are not calibrated probabilities.

[Numbered scripts and server commands](scripts/README.md) · [Data and provenance](data/README.md) · [Benchmark limitations](docs/BENCHMARKS.md) · [Algorithm selection](docs/DATA_TYPE_SELECTION.md)

## Results

**Each cell is AUPR / AUROC. Higher is better for both.** Bold marks the best shown value for each metric in that dataset, including ties, using unrounded scores. All 13 datasets are shown individually; no dataset averages.

| Dataset | Filtered raw ACAT (ours) | Filtered GCN + ACAT (ours) | GENIE3-RF | GRNBoost2 | PORTIA | CLR | ARACNE | Pearson |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DREAM4 MF100 · 1 | 0.2296 / 0.7436 | 0.2168 / 0.7431 | **0.2541** / **0.7545** | 0.2455 / 0.7345 | 0.2039 / 0.7065 | 0.2149 / 0.6865 | 0.1752 / 0.6119 | 0.1961 / 0.7379 |
| DREAM4 MF100 · 2 | 0.2667 / **0.7073** | 0.2472 / 0.6581 | 0.2709 / 0.6909 | 0.2398 / 0.6738 | 0.2136 / 0.6737 | 0.1987 / 0.6898 | 0.1553 / 0.5724 | **0.2724** / 0.7007 |
| DREAM4 MF100 · 3 | 0.3817 / **0.7555** | 0.3373 / 0.7459 | **0.3858** / 0.7505 | 0.3818 / 0.7544 | 0.3381 / 0.7474 | 0.3327 / 0.7322 | 0.3363 / 0.6672 | 0.3420 / 0.7494 |
| DREAM4 MF100 · 4 | **0.3484** / 0.7472 | 0.3319 / 0.7445 | 0.3428 / **0.7597** | 0.3460 / 0.7569 | 0.3380 / 0.7497 | 0.3311 / 0.7153 | 0.2796 / 0.6439 | 0.3045 / 0.7408 |
| DREAM4 MF100 · 5 | 0.3361 / **0.7627** | 0.3023 / 0.7434 | **0.3392** / 0.7580 | 0.3209 / 0.7515 | 0.2288 / 0.7008 | 0.3221 / 0.7311 | 0.3055 / 0.6537 | 0.2155 / 0.7475 |
| DREAM4 TS10 · 1 | 0.6581 / 0.7601 | **0.6962** / **0.8182** | 0.6543 / **0.8182** | 0.6370 / 0.8157 | 0.3782 / 0.5934 | 0.5320 / 0.6035 | 0.4944 / 0.5934 | 0.5358 / 0.6313 |
| DREAM4 TS10 · 2 | 0.5242 / **0.7299** | 0.5249 / 0.7193 | 0.4891 / 0.6872 | 0.4568 / 0.6791 | 0.3518 / 0.4947 | 0.4035 / 0.6136 | 0.3414 / 0.5053 | **0.5393** / 0.7273 |
| DREAM4 TS10 · 3 | 0.5769 / **0.7696** | 0.5859 / 0.7488 | 0.5625 / 0.6959 | **0.5947** / 0.6982 | 0.4828 / 0.5622 | 0.4773 / 0.6463 | 0.4817 / 0.5933 | 0.5381 / 0.6889 |
| DREAM4 TS10 · 4 | **0.5224** / 0.7727 | 0.4744 / 0.7323 | 0.4994 / **0.7904** | 0.4902 / **0.7904** | 0.4161 / 0.6288 | 0.4104 / 0.6818 | 0.4334 / 0.6566 | 0.4525 / 0.6540 |
| DREAM4 TS10 · 5 | **0.8368** / 0.8904 | 0.8184 / 0.8824 | 0.7964 / **0.9144** | 0.7683 / 0.8984 | 0.3586 / 0.6524 | 0.6827 / 0.7674 | 0.5412 / 0.7246 | 0.6945 / 0.8102 |
| DREAM5 simulated | 0.2775 / 0.8093 | 0.2654 / **0.8348** | 0.2901 / 0.8307 | 0.3289 / 0.8301 | **0.3716** / 0.8102 | 0.2221 / 0.7402 | 0.0957 / 0.5538 | 0.1893 / 0.7646 |
| DREAM5 E. coli | 0.1076 / 0.6632 | 0.0962 / 0.6514 | 0.0992 / **0.6900** | 0.1049 / 0.6809 | **0.1219** / 0.6463 | 0.0603 / 0.5892 | 0.0283 / 0.5131 | 0.0671 / 0.6134 |
| DREAM5 yeast | 0.0252 / **0.5646** | 0.0243 / 0.5442 | 0.0225 / 0.5442 | 0.0224 / 0.5460 | **0.0294** / 0.5561 | 0.0211 / 0.5211 | 0.0175 / 0.5005 | 0.0204 / 0.5315 |

MF100 = DREAM4 multifactorial, 100 genes; TS10 = DREAM4 time series, 10 genes. AUPR is average precision. Both CORGI variants use the same eligible algorithms on each dataset.

## Overall ranks — lower is better

![AUPR rank sums across 13 datasets, lower is better: filtered raw ACAT 59, GENIE3-RF 75, GRNBoost2 87, filtered GCN + ACAT 105, Pearson 189, PORTIA 202, CLR 211, ARACNE 288.5.](docs/figures/benchmark_rank_sums.png)

Ranks are calculated against all **29 methods** in the published comparison on each of the same 13 datasets, then summed. The chart shows the eight methods above. **Filtered raw ACAT has the lowest rank sum in this comparison.** Ten of the thirteen datasets are DREAM4 networks, including five 10-gene networks. Methods missing an eligible result on any dataset are excluded from this aggregate; time-series specialists remain in the full per-dataset results. PORTIA has higher AUPR on all three DREAM5 datasets. Statistical superiority has not been established.

**Combination choice:** retain equal-weight filtered raw ACAT. Giving algorithm families equal total weight reduced AUPR on 10 of the same 13 datasets; the eligible algorithms were identical in both versions. [Family-weighting comparison](results/benchmarks/family_weighted_acat/TABLES.md)

The chart sums each method’s AUPR ranks across datasets; it does not combine edge ranks. A simple raw rank-sum/rank-average ensemble is implemented and was explored earlier, but is **not yet included in this matched, filtered 13-dataset table**.

No known regulatory edges were used for training, algorithm selection or tuning. These are previously examined development benchmarks: DREAM4 uses undirected pairs; DREAM5 uses directed TF→target pairs and scores only explicitly labelled pairs. ACAT outputs are rank-based scores, not calibrated significance probabilities.

[Full benchmark results](docs/BENCHMARKS.md) · [Evaluation protocol and saved results](results/benchmarks/README.md)

<!-- COVID_RESULTS_START -->
## COVID-positive network

Filtered raw ACAT combines **21 algorithms** on **1,682 genes** from COVID-positive day 0/3/7 samples. After study QC and averaging duplicate patient/day samples, this run uses **590 observations from 297 patients**. dynGENIE3 uses the 205 patients with repeated visits; the other methods use pooled expression. No GCN or known regulatory edges were used in this run.

**Method selection:** these are 21 fast, available methods from the 48-entry registry, selected before inference using runtime, dependency and input-format constraints. This was not an exhaustive run of all potentially compatible methods. Each selected algorithm has equal weight in ACAT; no family weighting or GCN is applied. The top-10 support counts below describe the frozen ACAT edges and do not determine the network ranking.

![Top 50 ranked COVID network predictions: 42 genes and 50 directed edges. Orange marks the top 10; gray marks ranks 11–50.](experiments/covid_positive_longitudinal_2026-12/published/top50_cytoscape.png)

**Top 50 predictions, involving 42 genes.** Orange arrows are the top 10; gray arrows are ranks 11–50. Arrows show predicted orientation, not confirmed regulation.

### Top 10 edges and algorithm support

**Support means the edge is in an algorithm’s top 10 ordered non-self pairs with a positive score. All ties at the tenth position are included, so a tied list can contain more than 10 edges.** Ranks are calculated within each algorithm, not from ACAT. A range such as 1–2 gives the exact positions occupied by equal scores; no arbitrary ordering is imposed within ties. Undirected methods contribute the same association in both directions, so their support does not establish direction. Counts are out of all 21 methods, including correlated methods.

<details>
<summary>COVID: top 10 edges and algorithm support</summary>

| ACAT rank | Predicted edge | ACAT score | Algorithms with this edge in their top 10 (rank) | Total |
|---:|---|---:|---|---:|
| 1 | IGLL5 → IGLC1 | 6.0470 | ARACNE (1–2), C3NET (1–2), CLR (3–4), CMI2NI (9–10), DYNGENIE3 (7), ELASTICNET (1), GENIE3_ET (2), GENIE3_RF (2), GRNBOOST2 (10), INFERELATOR (1), MRNET (1–2), MRNETB (1–2), NARROMI (2), PCACMI (7–8), PEARSON (3–4), PORTIA (1) | **16/21** |
| 2 | IGLC1 → IGLL5 | 5.8518 | ARACNE (1–2), C3NET (1–2), CLR (3–4), CMI2NI (9–10), DYNGENIE3 (6), ELASTICNET (5), GENIE3_ET (7), INFERELATOR (3), MRNET (1–2), MRNETB (1–2), NARROMI (3), PCACMI (7–8), PEARSON (3–4), PORTIA (2) | **14/21** |
| 3 | C1QC → C1QB | 5.7391 | CLR (1–2), DYNGENIE3 (1), GENIE3_ET (1), GENIE3_RF (4), GRNBOOST2 (1) | **5/21** |
| 4 | C1QB → C1QC | 5.6429 | CLR (1–2), DYNGENIE3 (5), ELASTICNET (6), GENIE3_ET (3), GENIE3_RF (1), GRNBOOST2 (2), INFERELATOR (6), TIGRESS_LITE (5) | **8/21** |
| 5 | OAS3 → OAS2 | 5.6114 | ANOVA (2), ARACNE (5–6), C3NET (5–6), CMI2NI (3–4), MRNET (5–6), MRNETB (5–6), PCACMI (1–2), PEARSON (1–2) | **8/21** |
| 6 | OAS2 → OAS3 | 5.5450 | ANOVA (7), ARACNE (5–6), C3NET (5–6), CMI2NI (3–4), MRNET (5–6), MRNETB (5–6), PCACMI (1–2), PEARSON (1–2) | **8/21** |
| 7 | IFIT3 → RSAD2 | 5.5395 | ANOVA (6), ARACNE (3–4), C3NET (3–4), CMI2NI (1–2), INFERELATOR (10), MRNET (3–4), MRNETB (3–4), PCACMI (3–4) | **8/21** |
| 8 | RSAD2 → CMPK2 | 5.5319 | ANOVA (1), ARACNE (7–8), C3NET (7–8), INFERELATOR (2), MRNET (7–8), MRNETB (7–8), PEARSON (5–6) | **7/21** |
| 9 | RSAD2 → IFIT3 | 5.5148 | ARACNE (3–4), C3NET (3–4), CMI2NI (1–2), INFERELATOR (9), MRNET (3–4), MRNETB (3–4), PCACMI (3–4) | **7/21** |
| 10 | AC136475.9 → AC136475.5 | 5.3936 | DYNGENIE3 (9), ELASTICNET (2), GENIE3_ET (5), GENIE3_RF (5), INFERELATOR (4), NARROMI (6), PPCOR (3–4) | **7/21** |

</details>


### Exact ranks in every algorithm

Columns refer to the ACAT edge numbers above. Lower ranks are better. Bold marks top-10 support, including boundary ties. A tied range is the first through last position for that score; average ranks are also saved in the CSV.

<details>
<summary>COVID: exact algorithm ranks</summary>

| Algorithm | Edge 1 | Edge 2 | Edge 3 | Edge 4 | Edge 5 | Edge 6 | Edge 7 | Edge 8 | Edge 9 | Edge 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ANOVA | 392 | 87 | 4961 | 4137 | **2** | **7** | **6** | **1** | 16 | 608 |
| ARACNE | **1–2** | **1–2** | 467–468 | 467–468 | **5–6** | **5–6** | **3–4** | **7–8** | **3–4** | 95–96 |
| C3NET | **1–2** | **1–2** | 339–340 | 339–340 | **5–6** | **5–6** | **3–4** | **7–8** | **3–4** | 81–82 |
| CLR | **3–4** | **3–4** | **1–2** | **1–2** | 923–924 | 923–924 | 1067–1068 | 885–886 | 1067–1068 | 115–116 |
| CMI2NI | **9–10** | **9–10** | 7003–7004 | 7003–7004 | **3–4** | **3–4** | **1–2** | 19–20 | **1–2** | 605–606 |
| DYNGENIE3 | **7** | **6** | **1** | **5** | 2646 | 9543 | 838 | 16 | 2267 | **9** |
| ELASTICNET | **1** | **5** | 20 | **6** | 801 | 798 | 239 | 228 | 259 | **2** |
| GENIE3_ET | **2** | **7** | **1** | **3** | 1069 | 565 | 3132 | 300 | 351 | **5** |
| GENIE3_RF | **2** | 14 | **4** | **1** | 81 | 444 | 990 | 196 | 3129 | **5** |
| GRNBOOST2 | **10** | 52 | **1** | **2** | 6693 | 405 | 103 | 4041 | 750 | 68 |
| INFERELATOR | **1** | **3** | 24 | **6** | 13 | 1137 | **10** | **2** | **9** | **4** |
| KBOOST | 5501 | 4265 | 4568 | 5743 | 758–766 | 1427–1432 | 2413–2416 | 3186–3188 | 1887–1890 | 5894 |
| MRNET | **1–2** | **1–2** | 339–340 | 339–340 | **5–6** | **5–6** | **3–4** | **7–8** | **3–4** | 81–82 |
| MRNETB | **1–2** | **1–2** | 1529–1530 | 1529–1530 | **5–6** | **5–6** | **3–4** | **7–8** | **3–4** | 147–148 |
| NARROMI | **2** | **3** | 39 | 60 | 14 | 12 | 11 | 13 | 22 | **6** |
| PCACMI | **7–8** | **7–8** | 4511–4512 | 4511–4512 | **1–2** | **1–2** | **3–4** | 11–12 | **3–4** | 419–420 |
| PEARSON | **3–4** | **3–4** | 3045–3046 | 3045–3046 | **1–2** | **1–2** | 11–12 | **5–6** | 11–12 | 277–278 |
| PORTIA | **1** | **2** | 751 | 290 | 62 | 65 | 116 | 68 | 81 | 23 |
| PPCOR | 2004199–2004200 | 2004199–2004200 | 1185–1186 | 1185–1186 | 1206123–1206124 | 1206123–1206124 | 965593–965594 | 1553493–1553494 | 965593–965594 | **3–4** |
| TIGRESS_LITE | 22 | 59 | 37–38 | **5** | 2425–2623 | 3814–4112 | 9514–10291 | 3062–3296 | 4129–4424 | 148–150 |
| WGCNA | 131–132 | 131–132 | 10797–10798 | 10797–10798 | 153–154 | 153–154 | 159–160 | 181–182 | 159–160 | 276701–276702 |

</details>


ACAT scores are uncalibrated rank-based scores. These networks are exploratory predictions within the preselected upregulated gene set; no COVID regulatory gold standard was used, and no COVID AUPR/AUROC or validated-edge claim is made.

[Top-10 support table](experiments/covid_positive_longitudinal_2026-12/published/top10_algorithm_support.csv) · [Per-algorithm ranks and scores](experiments/covid_positive_longitudinal_2026-12/published/top10_algorithm_ranks.csv) · [Top-50 edge list](experiments/covid_positive_longitudinal_2026-12/published/top50_edges.csv) · [Run protocol](experiments/covid_positive_longitudinal_2026-12/README.md)

### Recovery of a known interferon-associated module

**CORGI recovered a known interferon-associated module containing RSAD2, CMPK2, IFIT1, IFIT2, IFIT3, OAS2, OAS3, HERC5 and IFI44L.** Within the frozen top-50 network, these nine genes are connected by 20 directed predictions representing 10 distinct gene pairs. This is a biologically coherent subnetwork, not a complete nine-gene clique or a newly discovered pathway.

The interpretation agrees with established biology. RSAD2 (viperin) converts CTP into ddhCTP; CMPK2 can supply CTP, and their coordinated expression and biochemical coupling were described before COVID-19. IFIT1–IFIT3 interaction and IFIT2/3 cooperation in antiviral RNA recognition and translation inhibition are also established. These findings provide biological context for the recovered associations, not evidence that one effector gene transcriptionally regulates another. [Gizzi et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6026066/), [Johnson et al., 2018](https://doi.org/10.1016/j.immuni.2018.01.014), [Fleith et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6007307/).

The source study already identified interferon-associated neutrophil states and reported persistence of the interferon signature in fatal cases. Our analysis therefore illustrates recovery of previously reported biology in the same cohort; it is not independent discovery of the COVID interferon response or its clinical association. [LaSalle et al., 2022](https://doi.org/10.1016/j.xcrm.2022.100779).

<details>
<summary>Biological interpretation and limitations</summary>

- **Specific cohort and selected genes:** these are enriched-neutrophil bulk RNA-seq samples from COVID-positive patients at days 0, 3 and 7. The 1,682 input genes were already selected as upregulated in the source study's COVID-positive versus negative comparison. Recovery of an antiviral module is therefore not an unbiased genome-wide validation or proof of generalization to other tissues, cohorts or species.
- **Shared activation can explain the edges:** coordinated interferon responses, sampling day, patient differences, treatment and residual cell-state composition can generate these associations. Most member methods use pooled expression; repeated observations are not independent patients. These factors were not adjusted away in the exploratory network.
- **Agreement and arrows are not mechanistic evidence:** related algorithms are not independent confirmations, and symmetric methods contribute reciprocal predictions. This network does not establish protein complexes, biochemical flux, simultaneous ISGF3 binding, or the direction of transcriptional regulation. Any incoming TF edge would remain a candidate, not a demonstrated driver.
- **Antiviral functions are context-dependent:** ddhCTP's chain-termination activity does not imply effective suppression of SARS-CoV-2 in these patients; coronavirus nsp14 can remove incorporated ddhCMP. IFI44L has also been reported to negatively regulate interferon responses, so interferon induction alone does not establish a uniformly protective effect. [SARS-CoV-2 proofreading study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9415739/), [IFI44L feedback study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6803278/).
- **No novel-biology or accuracy claim:** recognizing this module does not validate individual regulatory edges, identify the inducing interferon subtype, or establish a universal “number-one” COVID signature. No regulatory gold standard, precision/recall evaluation, causal experiment or formal enrichment test supports such claims here. Whether specific relationships persist beyond shared interferon activity would require a separate, predefined analysis and independent validation.

</details>


<!-- COVID_RESULTS_END -->
<!-- ARABIDOPSIS_RESULTS_START -->
## Arabidopsis roots and shoots

![Combined root and shoot nitrogen-associated modules: shoots above, five shared genes centrally, roots below.](experiments/arabidopsis_nitrogen_2018/published/combined_nitrogen_module.png)

**Shared centre, different organ networks.** PGD3, PGD1, NIR1, RFNR2 and FD3 are shown once in the central green band beside the schematic plant’s shoot–root junction. Additional genes in the selected shoot module are above; those in the selected root module are below. Orange edges occur in the shoot ranking, blue in the root ranking, and green in both, within each frozen top 100. Double-headed arrows represent two reciprocal predictions with the same organ membership. All 15 root and 26 shoot predictions are retained (35 distinct directed edges, six shared). Gene placement is schematic and does not establish organ-exclusive expression, biochemical flow or direct regulation.

[PNG](experiments/arabidopsis_nitrogen_2018/published/combined_nitrogen_module.png) · [Editable vector SVG](experiments/arabidopsis_nitrogen_2018/published/combined_nitrogen_module.svg) · [PDF](experiments/arabidopsis_nitrogen_2018/published/combined_nitrogen_module.pdf) · [Exact edges and organ ranks](experiments/arabidopsis_nitrogen_2018/published/combined_nitrogen_module_edges.csv)


Support means a positive-scoring edge in each algorithm’s **top 10 ordered pairs**, including all ties at tenth position. A rank range gives the exact positions tied at that score. Undirected algorithms contribute mirrored scores; their support does not establish regulation or direction. No regulatory gold standard was read. Names are from the supplied DEG workbook; missing names retain the AT locus identifier.

### Roots

[Module PNG](experiments/arabidopsis_nitrogen_2018/published/roots/nitrogen_module_cytoscape.png) · [Editable module](experiments/arabidopsis_nitrogen_2018/published/roots/nitrogen_module_cytoscape.cyjs) · [Full top-100 PNG](experiments/arabidopsis_nitrogen_2018/published/roots/top100_cytoscape.png) · [Editable Cytoscape network](experiments/arabidopsis_nitrogen_2018/published/roots/top100_cytoscape.cyjs) · [Top-100 edge list](experiments/arabidopsis_nitrogen_2018/published/roots/top100_edges.csv)

All 21 methods completed; 2,681 genes, 57 samples. Frozen top-1,000 ACAT scores were reproduced from the saved member outputs.

<details>
<summary>Roots: top 10 edges and algorithm support</summary>

| ACAT rank | Edge | ACAT score | Algorithms also ranking it in their top 10 (exact rank) | Count |
|---:|---|---:|---|---:|
| 1 | AT3G60750 → AT5G41670 | 5.9853 | ARACNE (1–2); C3NET (1–2); MRNET (1–2); MRNETB (1–2) | 4/21 |
| 2 | AT5G41670 → AT3G60750 | 5.9814 | ARACNE (1–2); C3NET (1–2); MRNET (1–2); MRNETB (1–2) | 4/21 |
| 3 | AT5G41670 → AT1G64190 | 5.9596 | ARACNE (7–8); C3NET (7–8); CMI2NI (3–4); INFERELATOR (7); MRNET (7–8); MRNETB (7–8); NARROMI (3); PCACMI (1–2); PEARSON (1–2) | 9/21 |
| 4 | AT1G64190 → AT5G41670 | 5.8856 | ARACNE (7–8); C3NET (7–8); CMI2NI (3–4); MRNET (7–8); MRNETB (7–8); PCACMI (1–2); PEARSON (1–2) | 7/21 |
| 5 | AT5G39890 → AT4G10270 | 5.8256 | CLR (1–2); ELASTICNET (5); GENIE3_ET (2); NARROMI (2) | 4/21 |
| 6 | AT5G05010 → AT4G34450 | 5.7717 | INFERELATOR (1–2); NARROMI (1) | 2/21 |
| 7 | AT2G41090 → AT1G80130 | 5.7606 | ELASTICNET (3); GENIE3_ET (10); NARROMI (5); TIGRESS_LITE (1) | 4/21 |
| 8 | AT5G41670 → NIR1 | 5.7217 | ARACNE (9–10); C3NET (9–10); CMI2NI (1–2); MRNET (9–10); MRNETB (9–10); PCACMI (5–6) | 6/21 |
| 9 | NIR1 → AT5G41670 | 5.7063 | ARACNE (9–10); C3NET (9–10); CMI2NI (1–2); MRNET (9–10); MRNETB (9–10); PCACMI (5–6) | 6/21 |
| 10 | WR3 → TRA2 | 5.6051 | ARACNE (3–4); C3NET (3–4); MRNET (3–4); MRNETB (3–4) | 4/21 |

</details>


#### Exact ranks across all algorithms

Columns refer to the ACAT edge ranks above. Bold indicates top-10 membership.

<details>
<summary>Roots: exact algorithm ranks</summary>

| Algorithm | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ANOVA | 165 | 129 | 312 | 191 | 29150 | 1293 | 365471 | 284 | 341 | 168 |
| ARACNE | **1–2** | **1–2** | **7–8** | **7–8** | 2147–2154 | 217–222 | 7113–7114 | **9–10** | **9–10** | **3–4** |
| C3NET | **1–2** | **1–2** | **7–8** | **7–8** | 1401–1404 | 191–196 | 3939–3940 | **9–10** | **9–10** | **3–4** |
| CLR | 85–86 | 85–86 | 103–104 | 103–104 | **1–2** | 1711–1712 | 23–24 | 107–108 | 107–108 | 71–72 |
| CMI2NI | 15–16 | 15–16 | **3–4** | **3–4** | 34297–34298 | 335–336 | 1668237–1668238 | **1–2** | **1–2** | 427–428 |
| DYNGENIE3 | 5748877 | 5337906 | 5519259 | 6779577 | 3849349 | 4404478 | 98953 | 668219 | 5828508 | 6851578 |
| ELASTICNET | 18865 | 15343 | 2878 | 2396 | **5** | 2902 | **3** | 4522 | 1941 | 8809 |
| GENIE3_ET | 643 | 1155 | 18572 | 103 | **2** | 36238 | **10** | 799 | 7052 | 697 |
| GENIE3_RF | 26945 | 3088 | 2571 | 8976 | 176 | 35787 | 4386 | 123 | 1650 | 1394 |
| GRNBOOST2 | 44572 | 182382 | 43797 | 390380 | 15608 | 17190 | 6587 | 32872 | 10908 | 156474 |
| INFERELATOR | 92867–7185080 | 278 | **7** | 277 | 142 | **1–2** | 1018 | 15 | 92867–7185080 | 472 |
| KBOOST | 3024 | 7440 | 3274 | 3021 | 5699 | 3240 | 6614 | 13797 | 3022 | 1171 |
| MRNET | **1–2** | **1–2** | **7–8** | **7–8** | 1399–1402 | 191–196 | 3945–3946 | **9–10** | **9–10** | **3–4** |
| MRNETB | **1–2** | **1–2** | **7–8** | **7–8** | 1171–1172 | 367–368 | 41159–41160 | **9–10** | **9–10** | **3–4** |
| NARROMI | 32 | 3106621–7185080 | **3** | 23 | **2** | **1** | **5** | 31 | 21 | 3106621–7185080 |
| PCACMI | 45–46 | 45–46 | **1–2** | **1–2** | 20845–20846 | 177–178 | 1401407–1401408 | **5–6** | **5–6** | 505–506 |
| PEARSON | 53–54 | 53–54 | **1–2** | **1–2** | 27601–27602 | 31–32 | 253709–253710 | 21–22 | 21–22 | 253–254 |
| PORTIA | 471 | 337 | 87 | 85 | 36 | 1224 | 160 | 74 | 52 | 1337 |
| PPCOR | 1389029–1389030 | 1389029–1389030 | 5897–5898 | 5897–5898 | 11473–11474 | 8727–8728 | 87483–87484 | 587–588 | 587–588 | 38995–38996 |
| TIGRESS_LITE | 7156–8164 | 4934–5597 | 4934–5597 | 2551–2884 | 20–24 | 36426–41928 | **1** | 3285–3732 | 1373–1528 | 13728–15695 |
| WGCNA | 1857–1858 | 1857–1858 | 113–114 | 113–114 | 20867–20868 | 49473–49474 | 581871–581872 | 11–12 | 11–12 | 11873–11874 |

</details>


[Support CSV](experiments/arabidopsis_nitrogen_2018/published/roots/top10_algorithm_support.csv) · [All exact ranks](experiments/arabidopsis_nitrogen_2018/published/roots/top10_algorithm_ranks.csv) · [Top 1,000 annotated edges](experiments/arabidopsis_nitrogen_2018/published/roots/top1000_annotated.csv) · [Runtime](experiments/arabidopsis_nitrogen_2018/published/roots/runtime.csv)

#### Root module: nitrogen assimilation and NADPH supply

**The root network contains a biologically coherent group connecting pentose-phosphate metabolism, electron transfer and nitrite reduction.** Among the seven genes below, the frozen top-100 network contains 15 directed predictions, including six of the top 10. PGD3–TKL1 occupies ranks 1–2, PGD3–PGD1 ranks 3–4, and PGD3–NIR1 ranks 8–9 (the two directions are counted separately). [Exact module edges](experiments/arabidopsis_nitrogen_2018/published/roots/nitrogen_module_edges.csv).

This module is included in the combined figure above, where edge colour identifies organ membership. In the separately linked Cytoscape view, orange marks overall ACAT ranks 1–10 and gray marks ranks 11–100. In both views, arrows are expression-derived predictions, not biochemical reaction arrows.

<details>
<summary>Root module: nitrogen assimilation and NADPH supply</summary>

| Gene / locus | Established function relevant to this group |
| --- | --- |
| **PGD3 — AT5G41670** | 6-phosphogluconate dehydrogenase; produces NADPH in the oxidative pentose phosphate pathway. [PGD study](https://academic.oup.com/plphys/article/171/1/192/6114929) |
| **PGD1 — AT1G64190** | Another 6-phosphogluconate dehydrogenase isoform, linking the same pathway to reductant supply. [PGD study](https://academic.oup.com/plphys/article/171/1/192/6114929) |
| **TKL1 — AT3G60750** | Transketolase; rearranges sugar phosphates in the nonoxidative pentose phosphate pathway. It does not itself produce NADPH. [Annotation](https://www.uniprot.org/uniprotkb/F4JBY2/entry) |
| **RFNR2 — AT1G30510** | Root-type ferredoxin–NADP reductase, connecting NADPH and ferredoxin electron transfer. [Annotation](https://www.ncbi.nlm.nih.gov/gene/839930) |
| **FD3 — AT2G27510** | Ferredoxin 3, an electron carrier. [Annotation](https://www.ncbi.nlm.nih.gov/gene/817297) |
| **NIR1 — AT2G15620** | Ferredoxin-dependent nitrite reductase, which reduces nitrite to ammonium. [Annotation](https://www.ncbi.nlm.nih.gov/nuccore/AY142685) |
| **AT4G25835** | Annotated AAA-type ATPase / P-loop NTPase-family protein. Its connection to nitrogen assimilation in this subnetwork remains unresolved. [Annotation](https://ncbi.nlm.nih.gov/geoprofiles/55557427) |

</details>


**Biochemical context.** In nonphotosynthetic root plastids, NADPH from the oxidative pentose phosphate pathway can supply electrons through root-type ferredoxin reductase and ferredoxin to nitrite reductase. This connects carbon metabolism to the reduction of nitrite into ammonium. [Wang et al., 2000](https://pmc.ncbi.nlm.nih.gov/articles/PMC149118/).

```mermaid
flowchart LR
    PPP["Oxidative pentose phosphate pathway<br/>PGD1 / PGD3"] -->|"produces"| NADPH["NADPH"]
    NADPH -->|"root FNR: RFNR2"| FD["Reduced ferredoxin<br/>FD3"]
    FD -->|"electron donation to NIR1"| NIR["Nitrite → ammonium"]
```

*This schematic summarizes known biochemical roles; it is not an inferred regulatory path. PGD1/PGD3 act on 6-phosphogluconate, not directly on glucose-6-phosphate. TKL1 participates in associated nonoxidative sugar-phosphate rearrangements. The displayed inferred network does not contain every step of the schematic: RFNR2 → FD3 and FD3 → NIR1 are absent from its top 100 edges.*

Earlier Arabidopsis experiments reported coordinated nitrate responses involving nitrite reductase, ferredoxin/reductase and pentose-phosphate enzymes, supporting this functional interpretation. Thus, CORGI brings together genes with a plausible shared role in the root nitrogen response. This is a qualitative biological observation, not a measured improvement in regulatory-edge accuracy. [Wang et al., 2003](https://pmc.ncbi.nlm.nih.gov/articles/PMC166997/).

### Shoots

[Module PNG](experiments/arabidopsis_nitrogen_2018/published/shoots/nitrogen_module_cytoscape.png) · [Editable module](experiments/arabidopsis_nitrogen_2018/published/shoots/nitrogen_module_cytoscape.cyjs) · [Full top-100 PNG](experiments/arabidopsis_nitrogen_2018/published/shoots/top100_cytoscape.png) · [Editable Cytoscape network](experiments/arabidopsis_nitrogen_2018/published/shoots/top100_cytoscape.cyjs) · [Top-100 edge list](experiments/arabidopsis_nitrogen_2018/published/shoots/top100_edges.csv)

All 21 methods completed; 2,166 genes, 56 samples. Frozen top-1,000 ACAT scores were reproduced from the saved member outputs.

<details>
<summary>Shoots: top 10 edges and algorithm support</summary>

| ACAT rank | Edge | ACAT score | Algorithms also ranking it in their top 10 (exact rank) | Count |
|---:|---|---:|---|---:|
| 1 | HSP81-2 → HSP81-3 | 6.1071 | ARACNE (1–2); C3NET (1–2); CLR (5–6); ELASTICNET (1); INFERELATOR (1–2); MRNET (1–2); MRNETB (1–2); NARROMI (2); PPCOR (1–2) | 9/21 |
| 2 | HSP81-3 → HSP81-2 | 6.0536 | ARACNE (1–2); C3NET (1–2); CLR (5–6); ELASTICNET (2); INFERELATOR (1–2); MRNET (1–2); MRNETB (1–2); NARROMI (3); PPCOR (1–2) | 9/21 |
| 3 | RACK1B_AT → RACK1C_AT | 5.5721 | ARACNE (9–10); C3NET (9–10); INFERELATOR (5); MRNET (9–10); NARROMI (1) | 5/21 |
| 4 | AT2G07698 → AT2G07725 | 5.5024 | ELASTICNET (10); GENIE3_ET (6); GENIE3_RF (1) | 3/21 |
| 5 | PGY2 → AT1G33120 | 5.4679 | PORTIA (1); PPCOR (5–6) | 2/21 |
| 6 | AT5G41670 → UPM1 | 5.4569 | CMI2NI (1–2); PCACMI (3–4); PEARSON (3–4) | 3/21 |
| 7 | UPM1 → AT5G41670 | 5.4563 | CMI2NI (1–2); PCACMI (3–4); PEARSON (3–4) | 3/21 |
| 8 | AT1G70600 → AT3G49910 | 5.4514 | ARACNE (3–4); C3NET (3–4); MRNET (3–4); MRNETB (3–4) | 4/21 |
| 9 | AT5G41670 → MDH | 5.4487 | CMI2NI (3–4); PCACMI (1–2); PEARSON (5–6) | 3/21 |
| 10 | MDH → AT5G41670 | 5.4422 | CMI2NI (3–4); PCACMI (1–2); PEARSON (5–6) | 3/21 |

</details>


#### Exact ranks across all algorithms

Columns refer to the ACAT edge ranks above. Bold indicates top-10 membership.

<details>
<summary>Shoots: exact algorithm ranks</summary>

| Algorithm | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ANOVA | 70749 | 151874 | 194932 | 71112 | 403736 | 3276 | 1702 | 178957 | 3171 | 1185 |
| ARACNE | **1–2** | **1–2** | **9–10** | 1281–1284 | 229–232 | 10065–4689390 | 10065–4689390 | **3–4** | 111–112 | 111–112 |
| C3NET | **1–2** | **1–2** | **9–10** | 815–816 | 201–202 | 3903–4689390 | 3903–4689390 | **3–4** | 103–104 | 103–104 |
| CLR | **5–6** | **5–6** | 135–136 | 17–18 | 645–646 | 10305–10306 | 10305–10306 | 397–398 | 3063–3064 | 3063–3064 |
| CMI2NI | 49–50 | 49–50 | 89–90 | 936277–936278 | 493–494 | **1–2** | **1–2** | 833–834 | **3–4** | **3–4** |
| DYNGENIE3 | 1163716 | 1404052 | 1151689 | 608933 | 4283356 | 3208010 | 4325007 | 3807784 | 4602627–4602628 | 4570734 |
| ELASTICNET | **1** | **2** | 7779 | **10** | 122 | 21893 | 34404 | 8432 | 12147 | 14709 |
| GENIE3_ET | 1105 | 2911 | 16554 | **6** | 14200 | 197 | 238 | 28187 | 4047 | 2950 |
| GENIE3_RF | 647 | 10282 | 34921 | **1** | 18285 | 22383 | 15404 | 3577 | 49349 | 24353 |
| GRNBOOST2 | 22293 | 64530 | 77673 | 1016 | 5914 | 485412 | 67800 | 36419 | 445156 | 3981 |
| INFERELATOR | **1–2** | **1–2** | **5** | 18 | 28 | 94 | 532 | 131 | 30 | 531 |
| KBOOST | 4976 | 2375 | 1622 | 5605 | 2941 | 13282 | 11228 | 3624 | 2981 | 1528 |
| MRNET | **1–2** | **1–2** | **9–10** | 801–802 | 199–200 | 26303–26304 | 26303–26304 | **3–4** | 101–102 | 101–102 |
| MRNETB | **1–2** | **1–2** | 11–12 | 473–474 | 131–132 | 1443–1444 | 1443–1444 | **3–4** | 141–142 | 141–142 |
| NARROMI | **2** | **3** | **1** | 1133 | 18 | 417509–4689390 | 417509–4689390 | 173 | 32 | 19 |
| PCACMI | 99–100 | 99–100 | 49–50 | 455525–455526 | 313–314 | **3–4** | **3–4** | 461–462 | **1–2** | **1–2** |
| PEARSON | 75–76 | 75–76 | 35–36 | 215951–215952 | 387–388 | **3–4** | **3–4** | 239–240 | **5–6** | **5–6** |
| PORTIA | 1027 | 897 | 977 | 128 | **1** | 37 | 29 | 13 | 44 | 80 |
| PPCOR | **1–2** | **1–2** | 3123–3124 | 74627–74628 | **5–6** | 169655–169656 | 169655–169656 | 45–46 | 102417–102418 | 102417–102418 |
| TIGRESS_LITE | 426–457 | 160–175 | 70445–82961 | 33–35 | 466–508 | 5120–6002 | 3777–4413 | 3240–3776 | 9975–11654 | 2151–2443 |
| WGCNA | 1831939–1831940 | 1831939–1831940 | 80689–80690 | 4325779–4325780 | 1852459–1852460 | 310775–310776 | 310775–310776 | 1345977–1345978 | 337469–337470 | 337469–337470 |

</details>


[Support CSV](experiments/arabidopsis_nitrogen_2018/published/shoots/top10_algorithm_support.csv) · [All exact ranks](experiments/arabidopsis_nitrogen_2018/published/shoots/top10_algorithm_ranks.csv) · [Top 1,000 annotated edges](experiments/arabidopsis_nitrogen_2018/published/shoots/top1000_annotated.csv) · [Runtime](experiments/arabidopsis_nitrogen_2018/published/shoots/runtime.csv)

#### Shoot module: nitrogen assimilation, cofactor synthesis and redox metabolism

**The selected shoot module contains 12 genes and 26 of the frozen top-100 predictions.** Four edges are in the overall top 10: PGD3 → UPM1 and its reverse (ranks 6 and 7), and PGD3 → MDH and its reverse (ranks 9 and 10). The shared nitrogen-associated genes are joined by proteins involved in cofactor synthesis and redox metabolism. [Exact module edges](experiments/arabidopsis_nitrogen_2018/published/shoots/nitrogen_module_edges.csv).

<details>
<summary>Shoot module: nitrogen assimilation, cofactor synthesis and redox metabolism</summary>

| Additional gene in the selected shoot module | Supported functional interpretation |
| --- | --- |
| **UPM1 — AT5G40850** | Uroporphyrinogen III methyltransferase, participating in siroheme biosynthesis. Siroheme is a cofactor for nitrite and sulfite reductases. UPM1 catalyses part of this pathway, rather than producing siroheme alone. [Experimental study](https://doi.org/10.1007/s12298-016-0363-1) |
| **MDH — AT3G47520** | Plastidial **NAD-dependent** malate dehydrogenase, implicated in plastid metabolism and chloroplast development. It is distinct from the NADP-dependent enzyme AT5G58330 associated with the light-regulated malate valve. [Experimental study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6139691/) |
| **G6PD3 — AT1G24280** | Plastidic glucose-6-phosphate dehydrogenase, contributing to NADPH production earlier in the oxidative pentose phosphate pathway than PGD1/PGD3; a lactonase step separates their reactions. [Annotation](https://www.ncbi.nlm.nih.gov/gene/839044) |
| **MDAR6 — AT1G63940** | Monodehydroascorbate reductase involved in ascorbate recycling, with chloroplast and mitochondrial localization evidence. This supports a redox-related interpretation, but the network does not measure antioxidant activity. [Protein annotation](https://www.ncbi.nlm.nih.gov/protein/NP_849840.1), [localization evidence](https://suba.live/factsheet/AT1G63940.1.html) |
| **ASR3 — AT2G33550** | Trihelix transcriptional repressor with an experimentally established role in immune-gene regulation. Its presence is a candidate link to transcriptional regulation, not evidence that it controls this nitrogen module. [Li et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4558661/) |
| **AT5G40470** | RNI-like superfamily protein; the biological meaning of its association with UPM1 remains unresolved. [Annotation](https://ncbi.nlm.nih.gov/geoprofiles/72645759) |
| **AT3G02910** | AIG2-like family protein; its association with UPM1 does not establish a specific stress or nitrogen-metabolism function. [Annotation](https://www.ncbi.nlm.nih.gov/gene/821189) |

</details>


The UPM1–PGD3 association is consistent with coordinated expression of cofactor-supply and reductant-supply machinery relevant to nitrite assimilation. MDH, G6PD3 and MDAR6 extend this functional context to plastid metabolism and redox processes. These are interpretations of gene functions and expression-derived associations; chlorophyll competition, metabolic flux, oxidative damage and growth–defense resource allocation were not measured by this analysis.

The source experiment followed a short nitrogen-supply response (KNO3 plus NH4NO3 versus KCl control). Consequently, these figures should not be described as demonstrating nitrogen-deficiency chlorosis or low-N photoprotection. [Varala et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6016767/).

#### What roots and shoots share

**Both selected modules contain PGD3, PGD1, NIR1, RFNR2 and FD3, but their wiring is not identical.** Three gene pairs are present in both directions in both top-100 networks:

<details>
<summary>What roots and shoots share</summary>

| Predicted pair (both directions) | Root ACAT ranks | Shoot ACAT ranks |
| --- | --- | --- |
| PGD3 → PGD1 / PGD1 → PGD3 | 3 / 4 | 78 / 87 |
| PGD3 → NIR1 / NIR1 → PGD3 | 8 / 9 | 26 / 27 |
| PGD3 → FD3 / FD3 → PGD3 | 21 / 22 | 52 / 91 |

</details>


RFNR2 connects directly to PGD3 and NIR1 in the root top 100; in the selected shoot module it instead connects through G6PD3 and MDAR6. The displayed shoot prediction is **RFNR2 → ASR3 (rank 83)**. The reverse **ASR3 → RFNR2 (rank 125)** occurs in the saved top 1,000 but outside this figure. Neither direction establishes direct regulation.

UPM1 and ASR3 also occur elsewhere in the full root top-100 network, so the extra nodes in the selected shoot module are **not necessarily shoot-specific genes**. The shared functional theme is coordinated nitrogen-assimilation and reductant-supply biology, with different highly ranked associations in the two organs. Different DEG candidate sets and post hoc selection of these modules prevent this comparison from establishing tissue-specific regulation or relative inference accuracy.

#### Why show these modules rather than every edge?

The combined main figure displays **selected modules within each organ’s frozen top 100**, retaining every edge between the listed module genes at that budget. It places the five shared genes centrally, shoot-module additions above and root-module additions below; the separate Cytoscape views remain downloadable. They were chosen after inspecting the networks and recognizing biological themes; they are illustrative examples, not an unbiased summary of the full rankings. The complete top-100 figures, editable networks and top-1,000 ranked edge tables remain linked for inspection.

<details>
<summary>Why show these modules rather than every edge?</summary>

| Display budget (ordered edges) | Root genes represented | Shoot genes represented |
| --- | --- | --- |
| Top 50 | 58 | 54 |
| Top 100 | 107 | 91 |
| Top 500 | 428 | 358 |

</details>


A larger display includes more predictions but does not establish more true interactions. Published studies use different rules: for example, EpiNet retained the top 10% and queried biological subnetworks, while an angiosperm GRN study examined subnetworks of increasing edge density. These are study-specific choices, not a universal 0.2 threshold. [EpiNet study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7918732/), [angiosperm GRN study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10321489/).

For CORGI, the exported ACAT scores are uncalibrated rank aggregates, not probabilities or correlations; a cutoff of 0.2 has no established biological interpretation. We retain the top-100 parent graphs for these illustrations. Top-50/top-100/top-500 comparisons can assess sensitivity to the display budget, but should not be used to choose whichever graph best matches a desired biological story.

#### Comparison with PORTIA at the same edge budget

**PORTIA recovers part of both highlighted modules, while filtered raw ACAT brings more of their selected connections into the top 100.** PORTIA is a relevant baseline because it achieved higher AUPR than filtered raw ACAT on all three DREAM5 datasets; that benchmark result does not determine which method is more accurate on these plant data. This comparison uses the existing frozen predictions from the same root/shoot gene universes, with direction preserved and no retraining or new cutoff selection.

<details>
<summary>Comparison with PORTIA at the same edge budget</summary>

| Selected module | CORGI module edges | Also in PORTIA’s top 100 | Retained |
| --- | ---: | ---: | ---: |
| Roots | 15 | 10 | 66.7% |
| Shoots | 26 | 8 | 30.8% |

</details>


In roots, PORTIA recovers the module connections among **PGD3, PGD1, NIR1 and RFNR2**, but its top 100 does not link TKL1, FD3 or AT4G25835 into this selected module. In shoots, it retains PGD3’s reciprocal connections with UPM1, MDH and PGD1, while several other branches rank lower. These statements concern edges among the selected module genes, not whether those genes appear elsewhere in PORTIA’s full network.

#### Selected connections ranked below PORTIA’s top 100

<details>
<summary>Selected connections ranked below PORTIA’s top 100</summary>

| Organ | Directed prediction | CORGI rank | PORTIA rank |
| --- | --- | ---: | ---: |
| Roots | TKL1 → PGD3 | 1 | 471 |
| Roots | PGD3 → TKL1 | 2 | 337 |
| Roots | PGD3 → FD3 | 21 | 233 |
| Roots | FD3 → PGD3 | 22 | 370 |
| Roots | PGD1 → AT4G25835 | 87 | 432 |
| Shoots | UPM1 → AT3G02910 | 31 | 2918 |
| Shoots | AT3G02910 → UPM1 | 32 | 13941 |
| Shoots | PGD3 → FD3 | 52 | 113 |
| Shoots | UPM1 → AT5G40470 | 73 | 503 |
| Shoots | AT5G40470 → UPM1 | 74 | 1559 |
| Shoots | RFNR2 → ASR3 | 83 | 1294 |

</details>


PORTIA also prioritizes connections absent from the highlighted CORGI module: **UPM1 → NIR1** (PORTIA rank 86, shoots); **PGD3 → MDAR6** (PORTIA rank 97, shoots). Across the complete top-100 lists, the methods share **23 root edges and 28 shoot edges**. Thus, this is a difference in prioritization, not simply a larger network from CORGI.

**Interpretation:** the broader recovery of these biologically coherent, selected modules is worth reporting as a descriptive case-study result. It does **not** establish greater biological accuracy, correct regulatory direction or novel regulation. The modules were selected after viewing CORGI, which favors their recovery by construction; PORTIA is also one of ACAT’s 21 members, so this is not independent validation. Edges missing from PORTIA’s top 100 are lower-ranked predictions, not disproven interactions. The FD3 shoot connection at rank 113 also illustrates sensitivity to the display budget. Reference interactions, perturbation or binding evidence would be needed to evaluate regulatory correctness.

[Summary](experiments/arabidopsis_nitrogen_2018/published/portia_comparison/summary.csv) · [All 41 module-edge ranks](experiments/arabidopsis_nitrogen_2018/published/portia_comparison/module_edge_ranks.csv) · [PORTIA root top 100](experiments/arabidopsis_nitrogen_2018/published/portia_comparison/roots_portia_top100.csv) · [PORTIA shoot top 100](experiments/arabidopsis_nitrogen_2018/published/portia_comparison/shoots_portia_top100.csv) · [Frozen source hashes and audit](experiments/arabidopsis_nitrogen_2018/published/portia_comparison/manifest.json)

#### ASR3–RFNR2: public binding and motif checks

**ASR3 → RFNR2 remains an unvalidated hypothesis.** RFNR2 is absent from the published ASR3 ChIP target list, but a peak assigned to its neighbor **AAE14 (AT1G30520)** falls within 2 kb upstream of RFNR2. The peak also overlaps AAE14's annotated 5′ region, so its regulatory target is ambiguous. Neither inspected ASR3 DAP peak file has an overlap with RFNR2's tested promoter windows or gene body. [ChIP study and Dataset S3](https://doi.org/10.1111/nph.18562).

<details>
<summary>ASR3–RFNR2: public binding and motif checks</summary>

| Evidence checked | Result | Interpretation |
| --- | --- | --- |
| Published ChIP candidate list | RFNR2 absent among 5,562 genes | An author-assigned target-list negative, not absence of all nearby binding |
| Nearby ChIP peak | Chr1:10,810,695–10,811,069; assigned to AAE14; reported enrichment 2.83× | 1,511–1,885 bp upstream of RFNR2's canonical TSS, but also inside the neighboring gene |
| ASR3 ampDAP / native DAP | No overlap with RFNR2's 1 kb / 2 kb promoter windows or gene body | No supporting proximal peak in those files; assays/quality differ |
| Exploratory motif inside ChIP peak | `TGCCCTTCT`; nominal p = 6.92 × 10⁻⁵; BH-adjusted p = 0.128 | Does not pass the fixed 0.05 criterion; sits 6–14 bp before AAE14's translation start |

</details>


<details>
<summary>ASR3–RFNR2: public binding and motif checks</summary>

| Motif scan region | Nominal matches (p ≤ 10⁻⁴) | Matches with BH-adjusted p ≤ 0.05 |
| --- | ---: | ---: |
| Exact 375-bp ChIP peak | 1 | 0 |
| RFNR2 canonical 2 kb promoter | 3 | 0 |
| AAE14 canonical 2 kb promoter | 1 | 0 |

</details>


Promoters include 2 kb upstream through 100 bp downstream of the transcription start. The regions overlap: their counts are **not independent**. Both strands were scanned once across 2,792 unique bases (5,568 position/strand tests), using chromosome-1 base frequencies and a predeclared uniform-background sensitivity check; neither background produced a corrected-significant candidate site. The strongest intergenic match is shared by both promoters and lies outside the ChIP peak.

**Motif limitation:** archived JASPAR2024 ASR3 **MA1733.2** was [removed from current JASPAR](https://jaspar.elixir.no/matrix/MA1733.2/); the profile-specific reason was not established. It also misses the published SAA1 control peak at the nominal threshold, so negative scans cannot exclude ASR3 binding. The motif comes from DAP-seq and is not independent evidence of that assay source. These checks do not demonstrate regulation of either RFNR2 or AAE14, or regulation in nitrogen-treated shoots. No ASR3-expression/perturbation analysis has been run here.

[Full methods, sources and reproducibility files](experiments/arabidopsis_nitrogen_2018/published/asr3_rfnr2/README.md) · [Motif region summaries](experiments/arabidopsis_nitrogen_2018/published/asr3_rfnr2/motif_analysis/region_summary.tsv) · [Exact motif hits](experiments/arabidopsis_nitrogen_2018/published/asr3_rfnr2/motif_analysis/chromosome1_reported_hits.tsv) · [ChIP target/coordinate audit](experiments/arabidopsis_nitrogen_2018/published/asr3_rfnr2/chip_target_table_check.json)

#### Inspect the frozen top-200 networks

Download the GraphML file and open **File → Import → Network from File** in Cytoscape. Gene symbols, stable locus IDs, ranks, scores and a `top10` edge flag are included. Set the node label to `symbol` if needed, then choose a layout. Direction is preserved in the file; arrows remain predictions rather than established regulatory direction.

<details>
<summary>Inspect the frozen top-200 networks</summary>

| Tissue | Directed edges | Genes | Cytoscape network | Edge table |
| --- | ---: | ---: | --- | --- |
| Shoots | 200 | 169 | [GraphML](experiments/arabidopsis_nitrogen_2018/published/shoots/top200_cytoscape.graphml) | [CSV](experiments/arabidopsis_nitrogen_2018/published/shoots/top200_edges.csv) |
| Roots | 200 | 209 | [GraphML](experiments/arabidopsis_nitrogen_2018/published/roots/top200_cytoscape.graphml) | [CSV](experiments/arabidopsis_nitrogen_2018/published/roots/top200_edges.csv) |

</details>


The shoot export contains RFNR2 → ASR3 at rank 83 and ASR3 → RFNR2 at rank 125. These are the unchanged first 200 ordered predictions, not a gene-selected subnetwork or a new biological significance cutoff. No algorithms or Cytoscape rendering were run for these exports.

### Interpretation limits

The two top-1,000 lists share 43 ordered edges. They have different DEG candidate universes; this is descriptive overlap, not a matched accuracy comparison.

ACAT scores are uncalibrated rank aggregates. These results measure agreement and expression-derived associations, not recovery of validated regulatory edges. AUPR/AUROC and claims of biological accuracy require separate independent evaluation.

**Agreement is not independent evidence.** ARACNE, C3NET, MRNET and MRNETB are related mutual-information methods. In this frozen run, ARACNE, MRNET and MRNETB use the same `minet` estimator (`spearman`, `disc="none"`) with different network-selection rules; C3NET uses its own mutual-information-based selection. Four agreeing methods therefore do not establish four independent confirmations. Repeated support from related methods can give a shared signal more influence in equal-weight ACAT; the support counts measure algorithm membership, not independent votes or biological confidence. The matching 1–2 ranks for the leading root pair reflect equal scores for its two mirrored directions. [Estimator documentation](https://bioconductor.org/packages/release/bioc/manuals/minet/man/minet.pdf)

**Co-expression can explain these connections.** Genes can respond together to nitrogen treatment, shared upstream regulators or other common influences without directly regulating one another. Symmetric association methods also contribute mirrored edges, so reciprocal arrows do not establish reciprocal regulation. This network does not demonstrate that NLP7 binds or controls these particular genes.

**Regulators were not restricted to transcription factors.** The root and shoot runs considered ordered pairs among their selected DEGs. A metabolic enzyme can therefore become a network hub without being a transcriptional regulator. Individual genes were annotated after inference; systematic TF-restricted inference has not been applied here.

**These are descriptive, selected examples.** The genes were already selected for differential expression, and this module was identified after viewing the network. Functional coherence is encouraging but is not an independent validation or a formal enrichment test. AT4G25835 cannot yet be assigned a nitrogen-metabolism role or dismissed as a stress bystander from these edges alone.
<!-- ARABIDOPSIS_RESULTS_END -->

## Repository layout

- `corgi/`: installable Python package and algorithm adapters.
- `scripts/`: numbered inference, combination, scoring and reporting entry points.
- `data/`: the 13 benchmark inputs and essential COVID/nitrogen study inputs; labels are evaluation-only.
- `experiments/`: the two retained biological workflows, compact published tables and network figures.
- `results/benchmarks/`: frozen evaluation tables, membership records and hashes.
- `tests/`, `hpc/`, `examples/`: tests, runtime setup helpers and a small working example.

The manuscript, exploratory GCN sweeps, duplicate raw archives and multi-gigabyte generated networks are excluded. Large inference outputs are regenerated into ignored run directories. [Migration provenance](docs/MIGRATION.md)
