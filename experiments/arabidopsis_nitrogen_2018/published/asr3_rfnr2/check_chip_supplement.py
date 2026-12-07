"""Check author-assigned targets AND nearby peaks in ASR3 Dataset S3.

Read-only source workbook. Run after check_binding.py to reuse fixed windows.
Usage: python check_chip_supplement.py /absolute/path/to/datasets3.xlsx
"""
import hashlib
import json
import sys
from pathlib import Path
from openpyxl import load_workbook

root = Path(__file__).resolve().parent
source = Path(sys.argv[1]).resolve()
sheet = load_workbook(source, read_only=True, data_only=True)['ASR3 target genes']
rows = list(sheet.iter_rows(min_row=3, values_only=True))
ids = [str(row[0]).strip().upper() for row in rows if row[0] is not None]
manifest = json.loads((root / 'manifest.json').read_text())
annotation = json.loads((root / 'rfnr2_annotation.json').read_text())
canonical = next(t for t in annotation['Transcript']
                 if t['id'] == annotation['canonical_transcript'].rstrip('.'))
overlaps = {}
for name, (chromosome, start, end) in manifest['windows_bed'].items():
    matches = []
    for row_number, row in enumerate(rows, 3):
        # The sheet's width=end-start+1 indicates inclusive peak coordinates.
        if str(row[1]) == chromosome and row[2] - 1 < end and row[3] > start:
            assert row[4] == row[3] - row[2] + 1
            matches.append(dict(row=row_number, assigned_gene=row[0],
                                start_1based=row[2], end_1based=row[3],
                                foldchange=row[7], minus_log10_qvalue=row[8],
                                upstream_bp_from_rfnr2_canonical_TSS=[
                                    row[2] - canonical['end'], row[3] - canonical['end']],
                                upstream_bp_from_rfnr2_canonical_translation_start=[
                                    row[2] - canonical['Translation']['end'],
                                    row[3] - canonical['Translation']['end']]))
    overlaps[name] = matches
report = dict(source=str(source), sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
              sheet=sheet.title, header_range='A1:I2', data_range='A3:I5564',
              candidate_gene_rows=len(ids), unique_candidate_genes=len(set(ids)),
              target_gene='AT1G30510', target_present='AT1G30510' in ids,
              positive_controls={g: [n for n, row in enumerate(rows, 3) if row[0] == g]
                                 for g in ['AT3G25510', 'AT4G36150']},
              author_scope=sheet['A1'].value, nearby_peak_overlaps=overlaps,
              interpretation='RFNR2 absent from assigned targets; a peak assigned to AT1G30520 overlaps the predeclared 2 kb RFNR2 promoter. Target attribution is ambiguous; direct regulation is unvalidated.')
(root / 'chip_target_table_check.json').write_text(json.dumps(report, indent=2) + '\n')
manifest['chip_result'] = report['interpretation']
manifest['chip_supplement_sha256'] = report['sha256']
(root / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print('Candidates:', len(ids), '| RFNR2 assigned target:', report['target_present'])
for name, matches in overlaps.items():
    print(name, len(matches))
