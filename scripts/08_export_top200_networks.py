#!/usr/bin/env python
"""Export frozen top-200 root/shoot rankings for Cytoscape; no inference."""
import csv
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
PUB = ROOT / 'experiments/arabidopsis_nitrogen_2018/published'
NS = 'http://graphml.graphdrawing.org/xmlns'
ET.register_namespace('', NS)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    for tissue in ('roots', 'shoots'):
        folder = PUB / tissue
        source = folder / 'top1000_annotated.csv'
        summary = json.loads((folder / 'summary.json').read_text())
        assert sha(source) == summary['files'][source.name], 'Frozen source hash changed'
        with source.open() as f:
            reader = csv.DictReader(f)
            fields = reader.fieldnames
            rows = list(reader)
        assert [int(r['rank']) for r in rows] == list(range(1,len(rows)+1))
        scores = [float(r['acat_rank_score']) for r in rows]
        assert all(math.isfinite(s) for s in scores)
        assert all(a>=b for a,b in zip(scores,scores[1:]))
        assert scores[199]>scores[200], 'Boundary tie: inspect before truncating'
        top = rows[:200]
        pairs = {(r['source'],r['target']) for r in top}
        assert len(pairs)==200 and all(a!=b for a,b in pairs)
        symbols = {}
        for r in top:
            for side in ('source','target'):
                gene, label = r[side], r[side+'_symbol'] or r[side]
                assert gene not in symbols or symbols[gene]==label
                symbols[gene]=label
        csv_path = folder/'top200_edges.csv'
        with csv_path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
            writer.writeheader();writer.writerows(top)
        graphml=ET.Element(f'{{{NS}}}graphml')
        def key(k,scope,name,dtype):
            ET.SubElement(graphml,f'{{{NS}}}key',{'id':k,'for':scope,'attr.name':name,'attr.type':dtype})
        for k in [('n0','node','name','string'),('n1','node','gene_id','string'),
                  ('n2','node','symbol','string'),('n3','node','is_asr3_rfnr2','boolean'),
                  ('e0','edge','acat_rank','int'),('e1','edge','acat_rank_score','double'),
                  ('e2','edge','top10','boolean'),('e3','edge','interaction','string')]:key(*k)
        graph=ET.SubElement(graphml,f'{{{NS}}}graph',{'id':f'{tissue}_filtered_raw_acat_top200','edgedefault':'directed'})
        def data(parent,k,value):ET.SubElement(parent,f'{{{NS}}}data',{'key':k}).text=str(value)
        for gene in sorted(symbols):
            n=ET.SubElement(graph,f'{{{NS}}}node',{'id':gene})
            for k,v in [('n0',symbols[gene]),('n1',gene),('n2',symbols[gene]),
                        ('n3',str(gene in ['AT2G33550','AT1G30510']).lower())]:data(n,k,v)
        for row in top:
            e=ET.SubElement(graph,f'{{{NS}}}edge',{'id':'edge_'+row['rank'],'source':row['source'],'target':row['target']})
            for k,v in [('e0',row['rank']),('e1',row['acat_rank_score']),
                        ('e2',str(int(row['rank'])<=10).lower()),('e3','predicted_association')]:data(e,k,v)
        graph_path=folder/'top200_cytoscape.graphml'
        ET.indent(graphml)
        ET.ElementTree(graphml).write(graph_path,encoding='utf-8',xml_declaration=True)
        saved=ET.parse(graph_path).getroot()
        edges=saved.findall(f'.//{{{NS}}}edge')
        assert {(e.attrib['source'],e.attrib['target']) for e in edges}==pairs
        assert len(saved.findall(f'.//{{{NS}}}node'))==len(symbols)
        manifest=dict(tissue=tissue,edge_budget=200,edges=len(top),nodes=len(symbols),
                      source='top1000_annotated.csv',source_sha256=sha(source),
                      source_summary_sha256=sha(folder/'summary.json'),
                      direction_preserved=True,rank_order_preserved=True,boundary_ties=False,
                      inference_executed=False,cutoff_tuned=False,
                      description='Display budget only; ACAT score is not a biological probability. Reciprocal predictions are separate edges.',
                      script_sha256=sha(Path(__file__)),
                      files={p.name:sha(p) for p in [csv_path,graph_path]})
        (folder/'top200_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
        print(f'{tissue}: {len(top)} directed edges, {len(symbols)} genes')

if __name__=='__main__':main()
