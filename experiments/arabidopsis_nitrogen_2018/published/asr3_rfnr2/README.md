# ASR3–RFNR2 binding and motif evidence (2026-12-07)

**The predicted connection remains unvalidated.** A nearby ChIP peak has ambiguous target attribution, and no candidate motif passes the fixed multiple-testing criterion. AAE14 is retained as an alternative target. These external checks were performed after inference; they did not train, tune or change CORGI predictions.

## What was checked

- **DAP:** no peak overlaps RFNR2's tested 1 kb / 2 kb promoter windows or gene body in GSM1925664 (ampDAP, 8,651 peaks) or GSM1925665 (native DAP, 377 peaks). Native DAP is designated `motif`, versus `motif+TFBS` for ampDAP; the files are not equivalent negative evidence.
- **ChIP:** RFNR2 is absent from 5,562 author-assigned targets. Row 731 assigns chr1:10,810,695–10,811,069 to AAE14/AT1G30520. This is also 1,511–1,885 bp upstream of RFNR2's canonical TSS. Published targets SAA1 and AT3G25510 were confirmed as controls. Candidate-list absence does not mean no nearby binding.
- **Motif:** the peak contains one nominal match (`TGCCCTTCT`, p=6.92e-5), but BH-adjusted p=0.128. It lies 6–14 bp before AAE14's translation start. No candidate site passes adjusted p≤0.05 under either predefined background.
- **Limitations:** the archived ASR3 motif was removed from JASPAR2026; the exact removal reason was not established. It misses the SAA1 control at p≤1e-4. Binding in ASR3-overexpressing seedlings is not proof of nitrogen-responsive shoot regulation, and motifs cannot assign the functional target gene.

The original CORGI shoot ranking contains RFNR2 → ASR3 at 83 and ASR3 → RFNR2 at 125. Neither prediction supplies binding or causal evidence. No expression/perturbation follow-up has been performed in this analysis.

## Evidence and audit

- [Binding findings and source URLs](FINDINGS.txt)
- [ChIP target membership and genomic overlaps](chip_target_table_check.json)
- [DAP overlap counts](dap_overlap.csv)
- [Descriptive ChIP coverage](chip_descriptive_coverage.csv): not an enrichment test or new peak call
- [Motif results and complete methods](motif_analysis/RESULTS.txt)
- [Frozen scan protocol](motif_analysis/protocol.json)
- [Region summaries](motif_analysis/region_summary.tsv)
- [Nominal motif hits](motif_analysis/chromosome1_reported_hits.tsv)
- [Uniform-background sensitivity](motif_analysis/uniform_sensitivity_reported_hits.tsv)
- [Positive controls](motif_analysis/control_summary.json)
- [Binding input hashes](manifest.json) and [motif inputs/software hashes](motif_analysis/scan_manifest.json)
- [Published Dataset S3 supplied by the user](../../../../data/XiaoYu_2022/nph18562-sup-0003-datasets3.xlsx), sheet `ASR3 target genes`, data rows 3–5564; [source paper](https://doi.org/10.1111/nph.18562)

Coordinates are TAIR10; reported peak/hit coordinates are one-based inclusive unless explicitly marked BED. Promoter windows overlap, so region counts are not independent. Motif BH correction includes all 5,568 unique position/strand tests, not just reported hits. The archived motif is exploratory and comes from the same DAP assay source, rather than providing independent validation of it.

## Reproduction

Run from this directory with the needed analysis dependencies already available. No script activates an environment. `check_chip_supplement.py` needs openpyxl; the motif scan needs numpy and pymemesuite 0.1.0a4. These optional research dependencies are not added to CORGI inference requirements.

```bash
python check_chip_supplement.py ../../../../data/XiaoYu_2022/nph18562-sup-0003-datasets3.xlsx
```

The motif input FASTAs, matrix and annotations are bundled. Download the chromosome used to calculate the primary background (ignored by Git), verify its SHA256 against `scan_manifest.json`, then rerun:

```bash
cd motif_analysis
curl -fL 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.chromosome.1.fa.gz' -o chr1.fa.gz
python scan_motifs.py
```

The script verifies the chromosome length, compares the locus with the independently downloaded REST sequence, checks all expected position/strand tests and reproduces every score on reverse-complement input. A terminal sentinel compensates for the documented-in-code final-window omission in the installed pymemesuite version. All-site TSVs are regenerated locally and ignored; compact summaries are tracked.

Re-running the initial DAP/coverage check requires the larger public input files named and hashed in `manifest.json` plus pyBigWig. Their URLs are in the manifest. Supply that downloaded cache explicitly:

```bash
python check_binding.py --cache /path/to/downloaded/public/data --out .
python check_chip_supplement.py ../../../../data/XiaoYu_2022/nph18562-sup-0003-datasets3.xlsx
```

Large public coverage tracks, genome files and local Python environments are not committed. `FINDINGS.txt` and `RESULTS.txt` preserve the original audit narrative and local execution details; the portable paths and commands above apply to this repository copy.
