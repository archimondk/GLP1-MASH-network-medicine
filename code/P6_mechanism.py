#!/usr/bin/env python3
"""
P6 : Knowledge-graph MECHANISM EXPLANATION layer (interpretable, no GNN).

Assembles the drug -> target -> network-bridge -> pathway/process -> MASH
evidence chain from data already computed, and overlays which MASH effector
genes semaglutide actually REVERSES (P5). This makes the "indirect mechanism"
concrete: GLP1R/GIPR are network-distant from the hepatic MASH module, yet
semaglutide normalises specific disease processes.

Outputs:
  P6_shortest_paths.tsv          receptor -> nearest module gene, path + distance
  P6_process_reversal_summary.tsv per disease-process: genes, #reversed, mean sema log2FC
  P6_mechanism_edges.tsv          edge list (drug/target/bridge/process/disease) for viz
"""
import argparse, csv, importlib.util
import networkx as nx

_P = importlib.util.spec_from_file_location(
    "p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)

RECEPTORS = ["GLP1R", "GIPR"]
DRUGS = {"semaglutide": ["GLP1R"], "tirzepatide": ["GLP1R", "GIPR"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--reversal", required=True)
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--out_prefix", default="P6")
    a = ap.parse_args()

    # module genes + disease_process + tier
    modrows = list(csv.DictReader(open(a.module, encoding="utf-8"), delimiter="\t"))
    proc = {r["approved_symbol"]: r.get("disease_process", "") for r in modrows}
    tier = {r["approved_symbol"]: r.get("module_tier", "") for r in modrows}
    mod_syms = list(proc)

    # P5 reversal per gene
    rev = {}
    for r in csv.DictReader(open(a.reversal, encoding="utf-8"), delimiter="\t"):
        rev[r["gene"]] = dict(sema_lfc=float(r["semaglutide_log2FC"]),
                              dis_dir=r["disease_dir"], reversed=r["reversed"] == "True")

    name2id, alias2id = p23.build_symbol_maps(a.info, a.aliases)
    sym2sid = {s: p23.map_symbol(s, name2id, alias2id) for s in set(mod_syms + RECEPTORS)}
    sid2sym = {v: k for k, v in sym2sid.items() if v}

    print("[graph] physical PPI (LCC) ...")
    G = p23.build_physical(a.links, 400)
    G = G.subgraph(max(nx.connected_components(G), key=len)).copy()

    mod_ids = [sym2sid[s] for s in mod_syms if sym2sid.get(s) in G]

    # ---- shortest receptor -> nearest module gene ----
    paths = []
    bridge_edges = set()
    for rec in RECEPTORS:
        rid = sym2sid.get(rec)
        if rid not in G:
            paths.append((rec, "NA", "", "receptor_not_in_LCC")); continue
        best = None
        for m in set(mod_ids):
            if m == rid:
                best = (0, [rid]); break
            try:
                d = nx.shortest_path_length(G, rid, m)
                if best is None or d < best[0]:
                    best = (d, nx.shortest_path(G, rid, m))
            except nx.NetworkXNoPath:
                continue
        if best:
            psym = [sid2sym.get(n, n) for n in best[1]]
            paths.append((rec, psym[-1], best[0], " -> ".join(psym)))
            for u, v in zip(best[1][:-1], best[1][1:]):
                bridge_edges.add((sid2sym.get(u, u), sid2sym.get(v, v)))

    with open(a.out_prefix + "_shortest_paths.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["receptor", "nearest_module_gene", "distance", "path"])
        for row in paths:
            w.writerow(row)

    # ---- per disease-process reversal summary ----
    from collections import defaultdict
    pg = defaultdict(list)
    for s in mod_syms:
        pg[proc.get(s, "") or "unannotated"].append(s)
    with open(a.out_prefix + "_process_reversal_summary.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["disease_process", "n_module_genes", "genes", "n_in_signature",
                    "n_reversed_by_sema", "mean_sema_log2FC"])
        for pname, genes in sorted(pg.items(), key=lambda x: -len(x[1])):
            insig = [g for g in genes if g in rev]
            nrev = sum(1 for g in insig if rev[g]["reversed"])
            mlfc = round(sum(rev[g]["sema_lfc"] for g in insig) / len(insig), 3) if insig else ""
            w.writerow([pname, len(genes), ";".join(genes), len(insig), nrev, mlfc])

    # ---- mechanism edge list for visualization ----
    with open(a.out_prefix + "_mechanism_edges.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["source", "target", "type", "note"])
        for drug, recs in DRUGS.items():
            for rc in recs:
                w.writerow([drug, rc, "drug_target", ""])
        for u, v in sorted(bridge_edges):
            w.writerow([u, v, "ppi_bridge", "network route receptor->module"])
        for s in mod_syms:
            r = rev.get(s)
            note = ("reversed_by_sema" if (r and r["reversed"]) else
                    ("not_reversed" if r else "not_in_signature"))
            w.writerow([s, proc.get(s, "") or "unannotated", "gene_process", note])
            w.writerow([proc.get(s, "") or "unannotated", "MASH", "process_disease", ""])

    # ---- console summary ----
    print("\n==== P6 mechanism explanation ====")
    print("Receptor -> nearest MASH-module gene (network route):")
    for rec, near, d, path in paths:
        print(f"  {rec}: dist={d} to {near}\n      {path}")
    print("\nDisease processes most REVERSED by semaglutide (module effectors):")
    scored = []
    for pname, genes in pg.items():
        insig = [g for g in genes if g in rev]
        if insig:
            nrev = sum(1 for g in insig if rev[g]["reversed"])
            mlfc = sum(rev[g]["sema_lfc"] for g in insig) / len(insig)
            scored.append((pname, len(genes), len(insig), nrev, mlfc))
    for pname, n, insig, nrev, mlfc in sorted(scored, key=lambda x: x[4])[:12]:
        print(f"  {pname:42s} genes={n:2d} inSig={insig:2d} reversed={nrev:2d} meanSemaLFC={mlfc:+.2f}")
    print(f"\n[out] {a.out_prefix}_shortest_paths.tsv / _process_reversal_summary.tsv / _mechanism_edges.tsv")


if __name__ == "__main__":
    main()
