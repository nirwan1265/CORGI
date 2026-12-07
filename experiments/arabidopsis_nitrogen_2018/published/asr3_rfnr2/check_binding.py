"""Audit downloaded public ASR3 data; no motif scanning or inference training.

Usage: python check_binding.py --cache /tmp/corgi_asr3_binding --out .
Requires numpy and pyBigWig; the latter was installed only in cache/pythonlibs.
Downloaded input URLs and SHA256 hashes are recorded in manifest.json.
"""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('--cache', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
args = p.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(args.cache / 'pythonlibs'))
import numpy as np
import pyBigWig

gene = json.loads((args.cache / 'rfnr2.json').read_text())
assert gene['id'] == 'AT1G30510' and gene['assembly_name'] == 'TAIR10'
assert gene['strand'] == -1
transcripts = gene['Transcript']
canonical = next(t for t in transcripts if t['id'] == gene['canonical_transcript'].rstrip('.'))
tss0 = canonical['end'] - 1
# BED: zero-based, half-open. Promoter includes -1000 through +100 bases
# relative to the minus-strand TSS; secondary window extends upstream to -2000.
windows = {
    'canonical_promoter_minus1000_plus100': ('1', tss0 - 100, tss0 + 1001),
    'canonical_promoter_minus2000_plus100': ('1', tss0 - 100, tss0 + 2001),
    'gene_body': ('1', gene['start'] - 1, gene['end']),
}
for t in transcripts:
    t0 = t['end'] - 1
    windows[t['id'] + '_promoter_minus2000_plus100'] = ('1', t0 - 100, t0 + 2001)

results = []
for accession in ['GSM1925664', 'GSM1925665']:
    with gzip.open(args.cache / (accession + '.narrowPeak.gz'), 'rt') as f:
        rows = [l.rstrip().split('\t') for l in f if l.strip()]
    for name, (chrom, start, end) in windows.items():
        hits = [r for r in rows if r[0].removeprefix('chr') == chrom
                and int(r[1]) < end and int(r[2]) > start]
        results.append(dict(accession=accession, total_peaks=len(rows), window=name,
                            chromosome=chrom, start_bed=start, end_bed=end, overlaps=len(hits)))
        assert not hits, 'Unexpected overlap: inspect coordinates and records'
with open(args.out / 'dap_overlap.csv', 'w') as f:
    writer = csv.DictWriter(f, fieldnames=list(results[0]))
    writer.writeheader(); writer.writerows(results)

# Descriptive coverage only: not a peak call, p-value or binding test.
coverage = []
for annotation in ['rfnr2.json', 'AT4G36150.json', 'AT3G25510.json']:
    g = json.loads((args.cache / annotation).read_text())
    if g['id'] == 'AT1G30510':
        start, end = windows['canonical_promoter_minus1000_plus100'][1:]
    else:
        t0 = g['start'] - 1 if g['strand'] == 1 else g['end'] - 1
        start, end = ((t0 - 1000, t0 + 101) if g['strand'] == 1
                      else (t0 - 100, t0 + 1001))
    for track in sorted(args.cache.glob('*.bw')):
        with pyBigWig.open(str(track)) as bw:
            values = np.asarray(bw.values(g['seq_region_name'], start, end))
            finite = np.isfinite(values)
            coverage.append(dict(gene=g['id'], track=track.name,
                                 start_bed=start, end_bed=end,
                                 covered_bases=int(finite.sum()),
                                 mean_supplied_signal=float(np.nanmean(values)),
                                 max_supplied_signal=float(np.nanmax(values))))
with open(args.out / 'chip_descriptive_coverage.csv', 'w') as f:
    writer = csv.DictWriter(f, fieldnames=list(coverage[0]))
    writer.writeheader(); writer.writerows(coverage)

inputs = []
for file in sorted(args.cache.iterdir()):
    if file.suffix not in ['.gz', '.bw', '.soft'] and file.name not in [
            'rfnr2.json', 'AT4G36150.json', 'AT3G25510.json', 'chip_geo.txt']:
        continue
    digest = hashlib.sha256()
    with open(file, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(chunk)
    inputs.append(dict(file=file.name, bytes=file.stat().st_size, sha256=digest.hexdigest()))
urls = []
for file in ['GSM1925664.soft', 'GSM1925665.soft', 'chip_geo.txt']:
    for line in (args.cache / file).read_text().splitlines():
        if line.startswith('!Sample_supplementary_file') and ' = ' in line:
            urls.append(line.split(' = ', 1)[1].replace('ftp://', 'https://'))
manifest = dict(date='2026-12-07', target='ASR3 AT2G33550 -> RFNR2 AT1G30510',
                assembly='TAIR10', windows_bed=windows, inputs=inputs,
                supplementary_urls=urls,
                annotation_url='https://rest.ensembl.org/lookup/id/AT1G30510?expand=1;content-type=application/json',
                dap_result='No overlap in either supplied peak file',
                chip_result='Unresolved: published target table inaccessible; coverage is not a called peak',
                motif_analysis_performed=False)
(args.out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
(args.out / 'rfnr2_annotation.json').write_text(json.dumps(gene, indent=2) + '\n')
print('Saved DAP overlap audit, descriptive ChIP coverage and input hashes.')
