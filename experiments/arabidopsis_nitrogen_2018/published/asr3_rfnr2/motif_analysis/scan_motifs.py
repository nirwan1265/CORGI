"""Frozen-region ASR3 motif scan using MEME Suite's FIMO implementation.

Run with pymemesuite, numpy available. No network calls; reads cached inputs.
Example: PYTHONPATH=/tmp/corgi_asr3_motif_libs python scan_motifs.py
The archived motif has been removed from JASPAR2026: exploratory use only.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import platform
import numpy as np
import pymemesuite
from pymemesuite.common import Alphabet, Background, MotifFile, Sequence
from pymemesuite.fimo import FIMO

ROOT = Path(__file__).resolve().parent
protocol = json.loads((ROOT / 'protocol.json').read_text())
regions = protocol['regions']
left = min(r['start'] for r in regions)
right = max(r['end'] for r in regions)

def read_fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        return ''.join(line.strip() for line in f if not line.startswith('>')).upper()

chromosome = read_fasta(ROOT / 'chr1.fa.gz')
assert len(chromosome) == 30427671, 'Unexpected TAIR10 chromosome 1 length'
sequence = chromosome[left-1:right]
assert sequence == read_fasta(ROOT / 'locus_crosscheck.fa'), 'REST/FTP sequence mismatch'
assert set(sequence) <= set('ACGT')
with open(ROOT / 'regions.fa', 'w') as f:
    for r in regions:
        f.write(f'>{r["name"]}|chr1:{r["start"]}-{r["end"]}|forward_genomic\n')
        seq = chromosome[r['start']-1:r['end']]
        f.write('\n'.join(seq[i:i+80] for i in range(0,len(seq),80))+'\n')
(ROOT / 'candidate_union.fa').write_text(f'>chr1_{left}_{right}\n{sequence}\n')

primary_bg = Background.from_sequences(Alphabet.dna(), Sequence(chromosome), rc=True, pseudo=0.1)
uniform_bg = Background.from_sequences(Alphabet.dna(), Sequence('ACGT'), rc=True, pseudo=0.1)
with MotifFile(str(ROOT / 'motif.meme'), pseudocount=protocol['pseudocount']) as f:
    motif = f.read()
width = len(motif.frequencies)

def bh(pvalues):
    values = np.asarray(pvalues, dtype=float)
    order = np.argsort(values, kind='stable')
    ranked = values[order] * len(values) / np.arange(1, len(values)+1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1].clip(0,1)
    out = np.empty(len(values)); out[order] = adjusted
    return out

# Independent arithmetic check of adjustment implementation.
assert np.allclose(bh([0.01,0.04,0.03,0.002]), [0.02,0.04,0.04,0.008])

def scan(seq, bg, offset, adjust):
    # FIMO uses a strict threshold: >1 retains even sites whose p-value is 1.
    # pymemesuite 0.1.0a4 omits the final valid start. Append a non-DNA
    # sentinel so the last real window is scanned; no scored window may
    # contain it. The exact count/uniqueness assertions below verify this.
    pattern = FIMO(threshold=1.0000001, both_strands=True).score_motif(
        motif, [Sequence(seq+'N', name=b'region')], bg)
    rows = []
    for hit in pattern.matched_elements:
        lo, hi = sorted([hit.start, hit.stop])
        matched = seq[lo-1:hi]
        if hit.strand == '-': matched = matched.translate(str.maketrans('ACGT','TGCA'))[::-1]
        assert len(matched) == width
        rows.append(dict(start=offset+lo-1, end=offset+hi-1, strand=hit.strand,
                         matched_sequence=matched, score=hit.score, pvalue=hit.pvalue))
    expected = 2*(len(seq)-width+1)
    assert len(rows) == expected, (len(rows), expected)
    assert len({(r['start'],r['strand']) for r in rows}) == expected
    if adjust:
        for r,q in zip(rows,bh([r['pvalue'] for r in rows])): r['bh_adjusted_p'] = float(q)
    return sorted(rows, key=lambda r:(r['pvalue'],r['start'],r['strand']))

def table(filename, rows):
    with open(ROOT / filename, 'w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)

summaries = []
for label,bg in [('chromosome1',primary_bg),('uniform_sensitivity',uniform_bg)]:
    rows = scan(sequence,bg,left,True)
    # Genomic-coordinate and strand verification on an independently reversed input.
    rc = sequence.translate(str.maketrans('ACGT','TGCA'))[::-1]
    reversed_rows = scan(rc,bg,1,False)
    original = {(r['start'],r['end'],r['strand']):r for r in rows}
    for r in reversed_rows:
        key = (left+len(sequence)-r['end'],left+len(sequence)-r['start'],
               '-' if r['strand']=='+' else '+')
        assert key in original
        assert np.isclose(original[key]['pvalue'],r['pvalue'],rtol=1e-10,atol=1e-15)
        assert np.isclose(original[key]['score'],r['score'],rtol=1e-10,atol=1e-12)
    for row in rows:
        row['regions'] = ';'.join(r['name'] for r in regions
                                  if row['start']>=r['start'] and row['end']<=r['end'])
    table(label+'_all_sites.tsv',rows)
    hits = [r for r in rows if r['pvalue']<=1e-4 or r['bh_adjusted_p']<=0.05]
    if hits: table(label+'_reported_hits.tsv',hits)
    for region in regions:
        local = [r for r in rows if region['start']<=r['start'] and r['end']<=region['end']]
        best = local[0]
        summaries.append(dict(background=label,region=region['name'],start=region['start'],
                              end=region['end'],length=region['end']-region['start']+1,
                              sites_tested=len(local),hits_bh05=sum(r['bh_adjusted_p']<=.05 for r in local),
                              hits_raw_p1e4=sum(r['pvalue']<=1e-4 for r in local),
                              best_start=best['start'],best_end=best['end'],best_strand=best['strand'],
                              best_sequence=best['matched_sequence'],best_pvalue=best['pvalue'],
                              best_bh_adjusted_p=best['bh_adjusted_p']))
table('region_summary.tsv',summaries)

controls = []
for name,filename,offset in [('SAA1','SAA1_peak.fa',17104495),
                             ('AT3G25510','AT3G25510_peak.fa',9268839)]:
    seq = read_fasta(ROOT/filename)
    rows = scan(seq,primary_bg,offset,False)
    table(name+'_control_sites.tsv',rows)
    controls.append(dict(control=name,length=len(seq),sites_tested=len(rows),
                         hits_raw_p1e4=sum(r['pvalue']<=1e-4 for r in rows),best=rows[0]))
(ROOT/'control_summary.json').write_text(json.dumps(controls,indent=2)+'\n')
manifest = dict(protocol_sha256=hashlib.sha256((ROOT/'protocol.json').read_bytes()).hexdigest(),
                python=platform.python_version(),pymemesuite=pymemesuite.__version__,
                motif=motif.name.decode(),width=width,
                scan_span_1based=[left,right],unique_basepairs=len(sequence),
                tests_per_background=2*(len(sequence)-width+1),
                primary_background=dict(zip('ACGT',list(primary_bg.frequencies))),
                primary_criterion='BH adjusted p<=0.05 across all unique candidate start/strand tests',
                sequence_crosscheck='Independent Ensembl REST locus equals FTP chromosome extraction',
                scanner_boundary_check='Append N sentinel to compensate pymemesuite final-window omission; assert every expected real start/strand is returned exactly once',
                strand_check='Every candidate score and p-value reproduced on reverse-complement input after genomic coordinate conversion, for both backgrounds',
                caveat='Archived ASR3 profile MA1733.2 removed from JASPAR2026; no assumption about the reason',
                files={})
for filename in ['protocol.json','motif.json','motif.meme','chr1.fa.gz','locus_crosscheck.fa',
                 'aae14_annotation.json','SAA1_peak.fa','AT3G25510_peak.fa','scan_motifs.py']:
    path=ROOT/filename
    manifest['files'][filename]=dict(bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
(ROOT/'scan_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
for r in summaries:
    if r['region'] in ['exact_ChIP_peak_assigned_AAE14','RFNR2_canonical_promoter_2000bp','AAE14_canonical_promoter_2000bp']:
        print(json.dumps(r))
print('CONTROLS',json.dumps(controls))
