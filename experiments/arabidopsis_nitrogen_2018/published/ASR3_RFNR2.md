### ASR3–RFNR2: public binding and motif checks

**ASR3 → RFNR2 remains an unvalidated hypothesis.** RFNR2 is absent from the published ASR3 ChIP target list, but a peak assigned to its neighbor **AAE14 (AT1G30520)** falls within 2 kb upstream of RFNR2. The peak also overlaps AAE14's annotated 5′ region, so its regulatory target is ambiguous. Neither inspected ASR3 DAP peak file has an overlap with RFNR2's tested promoter windows or gene body. [ChIP study and Dataset S3](https://doi.org/10.1111/nph.18562).

| Evidence checked | Result | Interpretation |
| --- | --- | --- |
| Published ChIP candidate list | RFNR2 absent among 5,562 genes | An author-assigned target-list negative, not absence of all nearby binding |
| Nearby ChIP peak | Chr1:10,810,695–10,811,069; assigned to AAE14; reported enrichment 2.83× | 1,511–1,885 bp upstream of RFNR2's canonical TSS, but also inside the neighboring gene |
| ASR3 ampDAP / native DAP | No overlap with RFNR2's 1 kb / 2 kb promoter windows or gene body | No supporting proximal peak in those files; assays/quality differ |
| Exploratory motif inside ChIP peak | `TGCCCTTCT`; nominal p = 6.92 × 10⁻⁵; BH-adjusted p = 0.128 | Does not pass the fixed 0.05 criterion; sits 6–14 bp before AAE14's translation start |

| Motif scan region | Nominal matches (p ≤ 10⁻⁴) | Matches with BH-adjusted p ≤ 0.05 |
| --- | ---: | ---: |
| Exact 375-bp ChIP peak | 1 | 0 |
| RFNR2 canonical 2 kb promoter | 3 | 0 |
| AAE14 canonical 2 kb promoter | 1 | 0 |

Promoters include 2 kb upstream through 100 bp downstream of the transcription start. The regions overlap: their counts are **not independent**. Both strands were scanned once across 2,792 unique bases (5,568 position/strand tests), using chromosome-1 base frequencies and a predeclared uniform-background sensitivity check; neither background produced a corrected-significant candidate site. The strongest intergenic match is shared by both promoters and lies outside the ChIP peak.

**Motif limitation:** archived JASPAR2024 ASR3 **MA1733.2** was [removed from current JASPAR](https://jaspar.elixir.no/matrix/MA1733.2/); the profile-specific reason was not established. It also misses the published SAA1 control peak at the nominal threshold, so negative scans cannot exclude ASR3 binding. The motif comes from DAP-seq and is not independent evidence of that assay source. These checks do not demonstrate regulation of either RFNR2 or AAE14, or regulation in nitrogen-treated shoots. No ASR3-expression/perturbation analysis has been run here.

[Full methods, sources and reproducibility files](asr3_rfnr2/README.md) · [Motif region summaries](asr3_rfnr2/motif_analysis/region_summary.tsv) · [Exact motif hits](asr3_rfnr2/motif_analysis/chromosome1_reported_hits.tsv) · [ChIP target/coordinate audit](asr3_rfnr2/chip_target_table_check.json)

### Inspect the frozen top-200 networks

Download the GraphML file and open **File → Import → Network from File** in Cytoscape. Gene symbols, stable locus IDs, ranks, scores and a `top10` edge flag are included. Set the node label to `symbol` if needed, then choose a layout. Direction is preserved in the file; arrows remain predictions rather than established regulatory direction.

| Tissue | Directed edges | Genes | Cytoscape network | Edge table |
| --- | ---: | ---: | --- | --- |
| Shoots | 200 | 169 | [GraphML](shoots/top200_cytoscape.graphml) | [CSV](shoots/top200_edges.csv) |
| Roots | 200 | 209 | [GraphML](roots/top200_cytoscape.graphml) | [CSV](roots/top200_edges.csv) |

The shoot export contains RFNR2 → ASR3 at rank 83 and ASR3 → RFNR2 at rank 125. These are the unchanged first 200 ordered predictions, not a gene-selected subnetwork or a new biological significance cutoff. No algorithms or Cytoscape rendering were run for these exports.
