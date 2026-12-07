### Comparison with PORTIA at the same edge budget

**PORTIA recovers part of both highlighted modules, while filtered raw ACAT brings more of their selected connections into the top 100.** PORTIA is a relevant baseline because it achieved higher AUPR than filtered raw ACAT on all three DREAM5 datasets; that benchmark result does not determine which method is more accurate on these plant data. This comparison uses the existing frozen predictions from the same root/shoot gene universes, with direction preserved and no retraining or new cutoff selection.

| Selected module | CORGI module edges | Also in PORTIA’s top 100 | Retained |
| --- | ---: | ---: | ---: |
| Roots | 15 | 10 | 66.7% |
| Shoots | 26 | 8 | 30.8% |

In roots, PORTIA recovers the module connections among **PGD3, PGD1, NIR1 and RFNR2**, but its top 100 does not link TKL1, FD3 or AT4G25835 into this selected module. In shoots, it retains PGD3’s reciprocal connections with UPM1, MDH and PGD1, while several other branches rank lower. These statements concern edges among the selected module genes, not whether those genes appear elsewhere in PORTIA’s full network.

### Selected connections ranked below PORTIA’s top 100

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

PORTIA also prioritizes connections absent from the highlighted CORGI module: **UPM1 → NIR1** (PORTIA rank 86, shoots); **PGD3 → MDAR6** (PORTIA rank 97, shoots). Across the complete top-100 lists, the methods share **23 root edges and 28 shoot edges**. Thus, this is a difference in prioritization, not simply a larger network from CORGI.

**Interpretation:** the broader recovery of these biologically coherent, selected modules is worth reporting as a descriptive case-study result. It does **not** establish greater biological accuracy, correct regulatory direction or novel regulation. The modules were selected after viewing CORGI, which favors their recovery by construction; PORTIA is also one of ACAT’s 21 members, so this is not independent validation. Edges missing from PORTIA’s top 100 are lower-ranked predictions, not disproven interactions. The FD3 shoot connection at rank 113 also illustrates sensitivity to the display budget. Reference interactions, perturbation or binding evidence would be needed to evaluate regulatory correctness.

[Summary](portia_comparison/summary.csv) · [All 41 module-edge ranks](portia_comparison/module_edge_ranks.csv) · [PORTIA root top 100](portia_comparison/roots_portia_top100.csv) · [PORTIA shoot top 100](portia_comparison/shoots_portia_top100.csv) · [Frozen source hashes and audit](portia_comparison/manifest.json)
