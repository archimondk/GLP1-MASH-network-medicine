#!/usr/bin/env python3
"""
D6 MASH/NASH  P2.3b : DISEASE-SPECIFIC liver co-expression layer (GSE135251).

Builds a MASH/liver co-expression network from GSE135251 (216 human liver
RNA-seq) and integrates it with the STRING physical PPI. A GLOBAL co-expression
background (top-variable genes) is included so the degree-preserving null stays
fair (random gene sets also carry co-expression edges).

Pipeline:
  1) load cached counts matrix (GSE135251_counts.npy, rows=ENSG, cols=samples)
  2) ENSG -> HGNC symbol (hgnc_complete_set.txt); collapse duplicates by sum
  3) log-CPM normalize; keep genes with CPM>=--min_cpm in >=--min_frac samples
  4) select genes = module genes UNION top --topn variable genes (background)
  5) Spearman correlation; edges where |r|>=--r_threshold
  6) map endpoints to STRING ids; integrate with physical PPI
  7) LCC + degree-preserving null for Full and Core, PPI-only vs PPI+liver-coexpr
  8) report core rescue; write summary + module v1.4

Reuses helpers from D6_MASH_NASH_P2_3_coexpression_integration.py.
"""
import argparse, csv, importlib.util
import numpy as np
import networkx as nx

_P = importlib.util.spec_from_file_location(
    "p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)


def ensg_to_symbol(hgnc_path):
    m = {}
    with open(hgnc_path, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ens = row.get("ensembl_gene_id", "").strip()
            sym = row.get("symbol", "").strip()
            if ens and sym:
                m[ens] = sym
    return m


def fmt(r):
    return f"{r['z']}/{r['p']:.3f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True); ap.add_argument("--hgnc", required=True)
    ap.add_argument("--counts", required=True); ap.add_argument("--genes", required=True)
    ap.add_argument("--topn", type=int, default=4000)
    ap.add_argument("--r_threshold", type=float, default=0.7)
    ap.add_argument("--min_cpm", type=float, default=1.0)
    ap.add_argument("--min_frac", type=float, default=0.5)
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out_prefix", default="D6_P2_3b")
    a = ap.parse_args()

    alls, core = p23.load_module(a.module)
    name2id, alias2id = p23.build_symbol_maps(a.info, a.aliases)
    sym2sid = {s: p23.map_symbol(s, name2id, alias2id) for s in alls}
    sym2sid = {s: v for s, v in sym2sid.items() if v}

    print("[expr] loading cached counts ...")
    M = np.load(a.counts)
    ensg = [l for l in open(a.genes).read().split("\n") if l]
    e2s = ensg_to_symbol(a.hgnc)

    sym_counts = {}
    for i, g in enumerate(ensg):
        s = e2s.get(g)
        if not s:
            continue
        sym_counts[s] = sym_counts.get(s, 0) + M[i]
    syms = sorted(sym_counts)
    C = np.vstack([sym_counts[s] for s in syms]).astype(float)
    print(f"[expr] {C.shape[0]} symbols x {C.shape[1]} samples")

    lib = C.sum(0); lib[lib == 0] = 1
    cpm = C / lib * 1e6
    keep = (cpm >= a.min_cpm).mean(1) >= a.min_frac
    logcpm = np.log2(cpm + 1)[keep]
    syms = [s for s, k in zip(syms, keep) if k]
    print(f"[expr] {len(syms)} genes pass expression filter")

    sidx = {s: i for i, s in enumerate(syms)}
    var = logcpm.var(1)
    order = np.argsort(var)[::-1]
    sel = sorted(set(order[:a.topn].tolist()) | {sidx[s] for s in alls if s in sidx})
    sub = logcpm[sel]
    sel_syms = [syms[i] for i in sel]
    print(f"[coexpr] correlating {len(sel_syms)} genes (top{a.topn} + module) ...")

    from scipy.stats import rankdata
    R = np.vstack([rankdata(row) for row in sub])
    Rc = R - R.mean(1, keepdims=True)
    nrm = np.sqrt((Rc ** 2).sum(1, keepdims=True)); nrm[nrm == 0] = 1e-9
    Corr = (Rc @ Rc.T) / (nrm @ nrm.T)
    iu = np.triu_indices(len(sel_syms), k=1)
    mask = np.abs(Corr[iu]) >= a.r_threshold
    ei, ej = iu[0][mask], iu[1][mask]
    print(f"[coexpr] {int(mask.sum()):,} co-expression edges at |r|>={a.r_threshold}")

    # map ALL selected genes -> STRING id (global background => fair null)
    sel_sid = {s: p23.map_symbol(s, name2id, alias2id) for s in sel_syms}

    print("[graph] physical PPI ...")
    G = p23.build_physical(a.links, 400)
    Gint = G.copy()
    added = 0
    for i, j in zip(ei.tolist(), ej.tolist()):
        si, sj = sel_sid.get(sel_syms[i]), sel_sid.get(sel_syms[j])
        if si and sj:
            Gint.add_edge(si, sj); added += 1
    print(f"[graph] added {added:,} mapped co-expr edges (global background) -> "
          f"integrated edges={Gint.number_of_edges():,}")

    full_ids = [sym2sid[s] for s in alls if s in sym2sid]
    core_ids = [sym2sid[s] for s in core if s in sym2sid]

    b1, n1, _ = p23.degree_bins(G)
    bf = p23.null_test(G, full_ids, b1, n1, a.n_rand)
    nf = p23.null_test(G, core_ids, b1, n1, a.n_rand)
    b2, n2, deg2 = p23.degree_bins(Gint)
    inf_ = p23.null_test(Gint, full_ids, b2, n2, a.n_rand)
    inc = p23.null_test(Gint, core_ids, b2, n2, a.n_rand)

    subI = Gint.subgraph(full_ids)
    lccset = max(nx.connected_components(subI), key=len) if subI.number_of_nodes() else set()
    core_in = sum(1 for c in core_ids if c in lccset)

    out = a.out_prefix + "_summary.tsv"
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["network", "module", "LCC", "n_in_graph", "internal_edges",
                    "null_mean", "null_sd", "z", "p"])
        for net, mod, r in [("PPI_only", "Full", bf), ("PPI_only", "Core", nf),
                            ("PPI+liver_coexpr", "Full", inf_),
                            ("PPI+liver_coexpr", "Core", inc)]:
            w.writerow([net, mod, r["lcc"], r["n"], r["edges"],
                        r["mean"], r["sd"], r["z"], r["p"]])
    v14 = a.out_prefix + "_module_v1_4.tsv"
    with open(v14, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["approved_symbol", "string_id", "tier",
                    "integrated_degree", "in_integrated_full_lcc"])
        for s in alls:
            sid = sym2sid.get(s, "")
            tier = "Core_seed" if s in core else "Pathway_extension"
            w.writerow([s, sid, tier, (deg2.get(sid, "") if sid else ""), sid in lccset])

    print(f"\n[out] {out}\n[out] {v14}")
    print("\n==== P2.3b  liver co-expression (GSE135251) ====")
    print("%-18s%10s%14s%10s%14s" % ("", "Full LCC", "Full z/p", "Core LCC", "Core z/p"))
    print("%-18s%10d%14s%10d%14s" % ("PPI only", bf["lcc"], fmt(bf), nf["lcc"], fmt(nf)))
    print("%-18s%10d%14s%10d%14s" % ("PPI+liver_coexpr", inf_["lcc"], fmt(inf_), inc["lcc"], fmt(inc)))
    print(f"\nCore genes in Full-module LCC: {core_in}/{len(core_ids)}")


if __name__ == "__main__":
    main()
