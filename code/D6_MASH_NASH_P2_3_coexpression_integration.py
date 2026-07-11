#!/usr/bin/env python3
"""
D6 MASH/NASH  P2.3 : Add a CO-EXPRESSION layer to rescue core-gene sparsity.

Problem from P2.2: the 26 core genetic seeds are PPI-peripheral, so the
disease module's connectivity is carried by generic signaling hubs and the
core-only module is not robustly connected. Fix: integrate a co-expression
layer so co-regulated genetic genes become linked, then re-test connectivity.

Two co-expression sources are supported:
  (A) --string_detailed 9606.protein.links.detailed.v12.0.txt.gz
      Uses STRING's own co-expression channel. Gives a GLOBAL co-expression
      network too, so the degree-preserving null stays rigorous. (recommended,
      1 extra download, fully reproducible)
  (B) --expr_matrix expr.tsv   (rows=gene symbols, cols=samples, tab-sep)
      Builds a MASH/liver-specific co-expression network by correlation.
      Disease-specific but the global null is approximated on the PPI layer.

Integrated graph = physical PPI (score>=--score_threshold)  UNION
                   co-expression edges (channel>=--coexp_threshold  or |r|>=--corr_threshold)

Then: LCC + degree-preserving randomization for Full and Core-only, compared
against the PPI-only baseline (P2.2).

EXAMPLE (source A, recommended):
  python3 D6_MASH_NASH_P2_3_coexpression_integration.py \
    --module D6_MASH_NASH_P2_1_QC_results_package/D6_MASH_NASH_disease_module_v1_1_QC_passed.tsv \
    --info 9606.protein.info.v12.0.txt.gz --aliases 9606.protein.aliases.v12.0.txt.gz \
    --links 9606.protein.physical.links.v12.0.txt.gz \
    --string_detailed 9606.protein.links.detailed.v12.0.txt.gz \
    --score_threshold 400 --coexp_threshold 300 --n_rand 1000 --out_prefix D6_P2_3

Needs: python3, networkx, numpy
"""
import argparse, gzip, csv, random
import numpy as np
import networkx as nx


def open_text(p):
    return gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, "r", encoding="utf-8")


def load_module(path):
    alls, core = [], []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            s = row["approved_symbol"].strip()
            alls.append(s)
            if row.get("module_tier") == "Core_seed":
                core.append(s)
    return sorted(set(alls)), sorted(set(core))


def build_symbol_maps(info_path, aliases_path):
    name2id, alias2id = {}, {}
    with open_text(info_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sid = row.get("#string_protein_id") or row.get("string_protein_id")
            pn = row.get("preferred_name")
            if sid and pn:
                name2id[pn.upper()] = sid
    with open_text(aliases_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sid = row.get("#string_protein_id") or row.get("string_protein_id")
            al = row.get("alias")
            if sid and al:
                alias2id.setdefault(al.upper(), set()).add(sid)
    return name2id, alias2id


def map_symbol(s, name2id, alias2id):
    u = s.upper()
    if u in name2id:
        return name2id[u]
    if u in alias2id and len(alias2id[u]) == 1:
        return next(iter(alias2id[u]))
    if u in alias2id:
        return sorted(alias2id[u])[0]
    return None


def build_physical(links_path, thr):
    G = nx.Graph()
    with open_text(links_path) as f:
        f.readline()
        for line in f:
            p1, p2, sc = line.split()
            if int(sc) >= thr:
                G.add_edge(p1, p2)
    return G


def add_coexpression_string(G, detailed_path, coexp_thr):
    """Add global co-expression edges from STRING detailed file.
    detailed columns: protein1 protein2 neighborhood fusion cooccurence
                      coexpression experimental database textmining combined_score
    """
    added = 0
    with open_text(detailed_path) as f:
        header = f.readline().split()
        ci = header.index("coexpression")
        for line in f:
            parts = line.split()
            if int(parts[ci]) >= coexp_thr:
                G.add_edge(parts[0], parts[1]); added += 1
    return added


def add_coexpression_expr(G, expr_path, module_ids, sym2id, corr_thr, method):
    import numpy as np
    genes, mat = [], []
    with open(expr_path, newline="", encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t"); next(r)
        for row in r:
            if not row:
                continue
            sid = sym2id.get(row[0].strip())
            if sid:
                genes.append(sid)
                mat.append([float(x) for x in row[1:]])
    X = np.array(mat)
    if method == "spearman":
        from scipy.stats import rankdata
        X = np.apply_along_axis(rankdata, 1, X)
    Xc = X - X.mean(1, keepdims=True)
    norm = np.sqrt((Xc ** 2).sum(1, keepdims=True)); norm[norm == 0] = 1e-9
    C = (Xc @ Xc.T) / (norm @ norm.T)
    added = 0
    for i in range(len(genes)):
        for j in range(i + 1, len(genes)):
            if abs(C[i, j]) >= corr_thr:
                G.add_edge(genes[i], genes[j]); added += 1
    return added


def degree_bins(G, min_per_bin=100):
    deg = dict(G.degree()); by = {}
    for n, d in deg.items():
        by.setdefault(d, []).append(n)
    bins, cur, cd = [], [], []
    for d in sorted(by):
        cur += by[d]; cd.append(d)
        if len(cur) >= min_per_bin:
            bins.append(list(cur)); cur, cd = [], []
    if cur:
        (bins[-1].extend(cur) if bins else bins.append(list(cur)))
    node2bin = {n: i for i, b in enumerate(bins) for n in b}
    return bins, node2bin, deg


def lcc(G, nodes):
    sub = G.subgraph([n for n in nodes if n in G])
    if sub.number_of_nodes() == 0:
        return 0, 0, 0
    return len(max(nx.connected_components(sub), key=len)), sub.number_of_nodes(), sub.number_of_edges()


def null_test(G, nodes, bins, node2bin, n_rand, seed=42):
    rng = random.Random(seed)
    obs, ning, nedg = lcc(G, nodes)
    inmod = [n for n in nodes if n in G]
    sizes = np.empty(n_rand, int)
    for i in range(n_rand):
        samp = set()
        for n in inmod:
            pool = bins[node2bin[n]]; p = rng.choice(pool); t = 0
            while p in samp and t < 25:
                p = rng.choice(pool); t += 1
            samp.add(p)
        sizes[i] = lcc(G, samp)[0]
    mu, sd = float(sizes.mean()), float(sizes.std(ddof=1) or 1e-9)
    return dict(lcc=obs, n=ning, edges=nedg, mean=round(mu, 2), sd=round(sd, 2),
               z=round((obs - mu) / sd, 3), p=float((np.sum(sizes >= obs) + 1) / (n_rand + 1)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--string_detailed"); ap.add_argument("--expr_matrix")
    ap.add_argument("--score_threshold", type=int, default=400)
    ap.add_argument("--coexp_threshold", type=int, default=300)
    ap.add_argument("--corr_threshold", type=float, default=0.5)
    ap.add_argument("--corr_method", default="spearman")
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out_prefix", default="D6_P2_3")
    a = ap.parse_args()
    if not (a.string_detailed or a.expr_matrix):
        ap.error("provide --string_detailed OR --expr_matrix")

    alls, core = load_module(a.module)
    name2id, alias2id = build_symbol_maps(a.info, a.aliases)
    sym2id = {s: map_symbol(s, name2id, alias2id) for s in alls}
    sym2id = {s: v for s, v in sym2id.items() if v}
    full_ids = [sym2id[s] for s in alls if s in sym2id]
    core_ids = [sym2id[s] for s in core if s in sym2id]

    print("[layer1] physical PPI ...")
    G = build_physical(a.links, a.score_threshold)
    print(f"  physical: nodes={G.number_of_nodes():,} edges={G.number_of_edges():,}")
    b1, n2b1, _ = degree_bins(G)
    base_full = null_test(G, full_ids, b1, n2b1, a.n_rand)
    base_core = null_test(G, core_ids, b1, n2b1, a.n_rand)

    if a.string_detailed:
        print("[layer2] STRING co-expression channel ...")
        added = add_coexpression_string(G, a.string_detailed, a.coexp_threshold)
        src = f"STRING coexpression>={a.coexp_threshold}"
    else:
        print("[layer2] expression-matrix co-expression ...")
        added = add_coexpression_expr(G, a.expr_matrix, full_ids, sym2id, a.corr_threshold, a.corr_method)
        src = f"expr |r|>={a.corr_threshold} ({a.corr_method})"
    print(f"  added {added:,} co-expression edges  -> integrated nodes={G.number_of_nodes():,} edges={G.number_of_edges():,}")

    b2, n2b2, deg2 = degree_bins(G)
    int_full = null_test(G, full_ids, b2, n2b2, a.n_rand)
    int_core = null_test(G, core_ids, b2, n2b2, a.n_rand)

    subI = G.subgraph(full_ids)
    lcc_full_set = max(nx.connected_components(subI), key=len) if subI.number_of_nodes() else set()
    core_in_lcc = sum(1 for c in core_ids if c in lcc_full_set)

    out = a.out_prefix + "_integration_summary.tsv"
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["network", "module", "LCC", "n_in_graph", "internal_edges",
                    "null_mean", "null_sd", "z", "p"])
        for tag, r in [("PPI_only", base_full), ("PPI_only", base_core),
                       ("PPI+coexpr", int_full), ("PPI+coexpr", int_core)]:
            mod = "Full" if r in (base_full, int_full) else "Core_only"
            w.writerow([tag, mod, r["lcc"], r["n"], r["edges"], r["mean"], r["sd"], r["z"], r["p"]])
    # module v1.3
    v13 = a.out_prefix + "_module_v1_3.tsv"
    with open(v13, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["approved_symbol", "string_id", "tier", "integrated_degree", "in_integrated_full_lcc"])
        for s in alls:
            sid = sym2id.get(s, "")
            tier = "Core_seed" if s in core else "Pathway_extension"
            w.writerow([s, sid, tier, (deg2.get(sid, "") if sid else ""), sid in lcc_full_set])

    print(f"\n[out] {out}\n[out] {v13}")
    print("\n==== P2.3  co-expression source:", src, "====")
    print(f"{'':11s}{'Full LCC':>10}{'Full z/p':>16}{'Core LCC':>10}{'Core z/p':>16}")
    zp = lambda r: f"{r['z']}/{r['p']:.3f}"
    print(f"{'PPI only':11s}{base_full['lcc']:>10}{zp(base_full):>16}{base_core['lcc']:>10}{zp(base_core):>16}")
    print(f"{'PPI+coexpr':11s}{int_full['lcc']:>10}{zp(int_full):>16}{int_core['lcc']:>10}{zp(int_core):>16}")
    print(f"\nCore genes now in the Full-module LCC: {core_in_lcc}/{len(core_ids)} "
          f"(was scattered under PPI-only). If Core-only p drops <0.05 and core_in_lcc "
          f"rises, the co-expression layer has rescued the genetic core.")


if __name__ == "__main__":
    main()
