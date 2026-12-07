#!/usr/bin/env python
"""Compare frozen PORTIA top-100 predictions with the selected CORGI modules.

Read-only with respect to all predictions: no inference, training, labels or tuning.
Full PORTIA outputs are supplied explicitly; they are not bundled in Git.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PUB = ROOT / "experiments/arabidopsis_nitrogen_2018/published"
SYMBOLS = {"AT5G41670":"PGD3", "AT1G64190":"PGD1", "AT2G15620":"NIR1",
    "AT1G30510":"RFNR2", "AT2G27510":"FD3", "AT3G60750":"TKL1",
    "AT5G40850":"UPM1", "AT3G47520":"MDH", "AT1G24280":"G6PD3",
    "AT1G63940":"MDAR6", "AT2G33550":"ASR3"}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()


def compare(tissue, source):
    folder = PUB / tissue
    summary = json.loads((folder/"summary.json").read_text())
    protocol = json.loads((folder/"protocol.json").read_text())
    assert not protocol["methods"]["PORTIA"]["symmetric"]
    source_hash = sha(source)
    assert source_hash == summary["member_hashes"]["PORTIA"], "Not the frozen PORTIA prediction"
    assert sha(folder/"protocol.json") == summary["protocol_sha256"]
    module_path = folder/"nitrogen_module_edges.csv"
    module_manifest = json.loads((folder/"module_figure_manifest.json").read_text())
    assert sha(module_path) == module_manifest["files"]["nitrogen_module_edges.csv"]
    assert sha(folder/"top100_edges.csv") == module_manifest["source_sha256"]
    module = pd.read_csv(module_path)
    assert module["rank"].le(100).all()
    assert not module[["source", "target"]].duplicated().any()
    acat_top = pd.read_csv(folder/"top100_edges.csv")
    expected = set(zip(module.source, module.target))
    assert expected <= set(zip(acat_top.source, acat_top.target))
    nodes = set(module.source) | set(module.target)
    edges = pd.read_csv(source, header=None, names=["source", "target", "score"],
                        dtype={"source":"category", "target":"category"})
    values = edges.score.to_numpy()
    assert len(values) >= 100 and np.isfinite(values).all() and (values >= 0).all()
    threshold = float(np.partition(values, -100)[-100])
    assert threshold > 0
    top = edges[edges.score.ge(threshold)].sort_values("score", ascending=False).copy()
    # Include every tie at position 100; in these frozen outputs there are none.
    assert int((values == threshold).sum()) == 1 and len(top) == 100
    pairs = set(zip(top.source, top.target))
    inside = top[top.source.isin(nodes) & top.target.isin(nodes)]
    represented = set(inside.source) | set(inside.target)
    selected = edges[edges.source.isin(nodes) & edges.target.isin(nodes)]
    lookup = {(a,b):float(s) for a,b,s in selected.itertuples(index=False, name=None)}
    rows = []
    for row in module.itertuples():
        score = lookup.get((row.source, row.target), 0.0)
        assert score > 0, "A zero-score candidate requires accounting for omitted-pair ties"
        first = 1 + int(np.count_nonzero(values > score))
        last = first - 1 + int(np.count_nonzero(values == score))
        rows.append(dict(tissue=tissue, source=row.source, target=row.target,
            source_symbol=SYMBOLS.get(row.source,row.source), target_symbol=SYMBOLS.get(row.target,row.target),
            acat_rank=int(row.rank), portia_score=score, portia_min_rank=first,
            portia_max_rank=last, in_portia_top100=(row.source,row.target) in pairs))
    # Cross-check ranks with pandas on the complete saved output, not the module subset.
    ranks = edges.score.rank(method="min", ascending=False)
    rank_lookup = {(edges.at[i,"source"],edges.at[i,"target"]):int(ranks.at[i]) for i in selected.index}
    assert all(rank_lookup[x["source"],x["target"]] == x["portia_min_rank"] for x in rows)
    top.insert(0,"portia_rank",range(1,101))
    top["source_symbol"] = [SYMBOLS.get(x,x) for x in top.source]
    top["target_symbol"] = [SYMBOLS.get(x,x) for x in top.target]
    top["in_selected_corgi_module"] = [(a,b) in expected for a,b in zip(top.source,top.target)]
    top["both_genes_in_selected_module"] = top.source.isin(nodes) & top.target.isin(nodes)
    stats = dict(tissue=tissue, corgi_module_edges=len(expected),
        portia_top100_edges=len(top), matching_directed_edges=len(pairs & expected),
        fraction_retained=len(pairs & expected)/len(expected),
        corgi_module_genes=len(nodes), portia_connected_module_genes=len(represented),
        portia_edges_among_module_genes=len(inside),
        extra_portia_edges_among_module_genes=len(set(zip(inside.source,inside.target))-expected),
        full_top100_overlap=len(pairs & set(zip(acat_top.source,acat_top.target))),
        corgi_module_unordered_pairs=len({frozenset(x) for x in expected}),
        matching_unordered_pairs=len({frozenset(x) for x in expected}&{frozenset(x) for x in pairs}),
        boundary_ties=1)
    evidence = dict(portia_sha256=source_hash, module_sha256=sha(module_path),
                    acat_top100_sha256=sha(folder/"top100_edges.csv"),
                    protocol_sha256=sha(folder/"protocol.json"))
    return stats, rows, top, evidence


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--roots-portia", required=True, type=Path)
    ap.add_argument("--shoots-portia", required=True, type=Path)
    args = ap.parse_args()
    results = {t:compare(t, getattr(args, t+"_portia")) for t in ("roots","shoots")}
    out = PUB/"portia_comparison"
    out.mkdir(exist_ok=True)
    stats = pd.DataFrame([r[0] for r in results.values()])
    details = pd.DataFrame([row for r in results.values() for row in r[1]])
    stats.to_csv(out/"summary.csv", index=False, lineterminator="\n")
    details.to_csv(out/"module_edge_ranks.csv", index=False, lineterminator="\n")
    for tissue, result in results.items():
        result[2].to_csv(out/f"{tissue}_portia_top100.csv", index=False, lineterminator="\n")
    manifest = dict(comparison="Frozen PORTIA versus selected CORGI modules at top 100",
        edge_budget=100, preserve_direction=True,
        boundary_rule="Positive scores, including all ties at position 100; neither output has a boundary tie",
        module_selection="Post hoc modules selected from CORGI top-100 graphs; not an unbiased accuracy test",
        portia_is_acat_member=True, regulatory_labels_read=False, inference_executed=False,
        sources={t:r[3] for t,r in results.items()}, script_sha256=sha(Path(__file__)),
        outputs={p.name:sha(p) for p in sorted(out.glob("*.csv"))})
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    lines=["### Comparison with PORTIA at the same edge budget", "",
        "**PORTIA recovers part of both highlighted modules, while filtered raw ACAT brings more of their selected connections into the top 100.** PORTIA is a relevant baseline because it achieved higher AUPR than filtered raw ACAT on all three DREAM5 datasets; that benchmark result does not determine which method is more accurate on these plant data. This comparison uses the existing frozen predictions from the same root/shoot gene universes, with direction preserved and no retraining or new cutoff selection.", "",
        "| Selected module | CORGI module edges | Also in PORTIA’s top 100 | Retained |", "| --- | ---: | ---: | ---: |"]
    for s in stats.itertuples():
        lines.append(f"| {s.tissue.title()} | {s.corgi_module_edges} | {s.matching_directed_edges} | {100*s.fraction_retained:.1f}% |")
    lines += ["", "In roots, PORTIA recovers the module connections among **PGD3, PGD1, NIR1 and RFNR2**, but its top 100 does not link TKL1, FD3 or AT4G25835 into this selected module. In shoots, it retains PGD3’s reciprocal connections with UPM1, MDH and PGD1, while several other branches rank lower. These statements concern edges among the selected module genes, not whether those genes appear elsewhere in PORTIA’s full network.", "",
        "### Selected connections ranked below PORTIA’s top 100", "",
        "| Organ | Directed prediction | CORGI rank | PORTIA rank |", "| --- | --- | ---: | ---: |"]
    wanted={('roots','AT3G60750','AT5G41670'),('roots','AT5G41670','AT3G60750'),
        ('roots','AT5G41670','AT2G27510'),('roots','AT2G27510','AT5G41670'),
        ('roots','AT1G64190','AT4G25835'),('shoots','AT5G40850','AT3G02910'),
        ('shoots','AT3G02910','AT5G40850'),('shoots','AT5G40850','AT5G40470'),
        ('shoots','AT5G40470','AT5G40850'),('shoots','AT1G30510','AT2G33550'),
        ('shoots','AT5G41670','AT2G27510')}
    for x in details.itertuples():
        if (x.tissue,x.source,x.target) in wanted:
            label=str(x.portia_min_rank) if x.portia_min_rank==x.portia_max_rank else f"{x.portia_min_rank}–{x.portia_max_rank}"
            lines.append(f"| {x.tissue.title()} | {x.source_symbol} → {x.target_symbol} | {x.acat_rank} | {label} |")
    extras=[]
    for tissue,r in results.items():
        for x in r[2].itertuples():
            if x.both_genes_in_selected_module and not x.in_selected_corgi_module:
                extras.append(f"**{x.source_symbol} → {x.target_symbol}** (PORTIA rank {x.portia_rank}, {tissue})")
    lines += ["", "PORTIA also prioritizes connections absent from the highlighted CORGI module: "+"; ".join(extras)+". Across the complete top-100 lists, the methods share **23 root edges and 28 shoot edges**. Thus, this is a difference in prioritization, not simply a larger network from CORGI.", "",
        "**Interpretation:** the broader recovery of these biologically coherent, selected modules is worth reporting as a descriptive case-study result. It does **not** establish greater biological accuracy, correct regulatory direction or novel regulation. The modules were selected after viewing CORGI, which favors their recovery by construction; PORTIA is also one of ACAT’s 21 members, so this is not independent validation. Edges missing from PORTIA’s top 100 are lower-ranked predictions, not disproven interactions. The FD3 shoot connection at rank 113 also illustrates sensitivity to the display budget. Reference interactions, perturbation or binding evidence would be needed to evaluate regulatory correctness.", "",
        "[Summary](portia_comparison/summary.csv) · [All 41 module-edge ranks](portia_comparison/module_edge_ranks.csv) · [PORTIA root top 100](portia_comparison/roots_portia_top100.csv) · [PORTIA shoot top 100](portia_comparison/shoots_portia_top100.csv) · [Frozen source hashes and audit](portia_comparison/manifest.json)", ""]
    (PUB/"PORTIA_COMPARISON.md").write_text("\n".join(lines))
    print(stats[["tissue","corgi_module_edges","matching_directed_edges","full_top100_overlap"]].to_string(index=False))

if __name__ == "__main__":
    main()
