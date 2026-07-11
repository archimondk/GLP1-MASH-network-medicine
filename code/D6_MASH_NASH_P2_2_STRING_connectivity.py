#!/usr/bin/env python3
"""
D6 MASH/NASH  P2.2 : Formal STRING v12.0 PPI mapping + module connectivity test.

What this does (the full P2.2 spec):
  1) Load the QC-passed disease module (v1.1).
  2) Map approved gene symbols -> STRING v12.0 protein IDs
     (via protein.info preferred_name + protein.aliases).
  3) Build the human PPI graph from STRING links at a chosen combined-score
     threshold (default 400 = medium confidence).
  4) Compute each module gene's REAL global network degree.
  5) Largest Connected Component (LCC) of the module inside the PPI graph.
  6) Significance by DEGREE-PRESERVING randomization (Menche 2015 / Guney 2016):
     draw random gene sets that match the module's degree profile, recompute
     LCC each time -> z-score + empirical p-value.
  7) Run this for BOTH the Full module and the Core-only module (sensitivity to
     pathway-extension / hub inflation).
  8) Emit module v1.2 (with string_id, global_degree, in_lcc) + a P2.2 summary.

------------------------------------------------------------------------------
REQUIRED INPUT FILES (download once from STRING, put beside this script):
  https://string-db.org/cgi/download  (organism: Homo sapiens, 9606)
    - 9606.protein.info.v12.0.txt.gz
    - 9606.protein.aliases.v12.0.txt.gz
    - 9606.protein.physical.links.v12.0.txt.gz     (recommended: physical PPI)
      (or 9606.protein.links.v12.0.txt.gz for the full functional network)

EXAMPLE:
  python3 D6_MASH_NASH_P2_2_STRING_connectivity.py \
    --module D6_MASH_NASH_disease_module_v1_1_QC_passed.tsv \
    --info    9606.protein.info.v12.0.txt.gz \
    --aliases 9606.protein.aliases.v12.0.txt.gz \
    --links   9606.protein.physical.links.v12.0.txt.gz \
    --score_threshold 400 --n_rand 1000 --out_prefix D6_P2_2

Needs: python3, networkx, numpy  (pip install networkx numpy)
------------------------------------------------------------------------------
"""
import argparse, gzip, csv, random, sys
import numpy as np
import networkx as nx


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") \
        else open(path, "r", encoding="utf-8")


def load_module(path):
    """Return (all_symbols, core_symbols) from the QC-passed module TSV."""
    all_syms, core_syms = [], []
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            s = row["approved_symbol"].strip()
            all_syms.append(s)
            if row.get("module_tier", "") == "Core_seed":
                core_syms.append(s)
    return sorted(set(all_syms)), sorted(set(core_syms))


def build_symbol_maps(info_path, aliases_path):
    """symbol/alias (UPPER) -> STRING protein id."""
    preferred = {}          # STRING id -> preferred_name
    name2id = {}            # preferred_name(UPPER) -> STRING id
    with open_text(info_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            sid = (row.get("#string_protein_id") or row.get("string_protein_id")
                   or row.get("protein_external_id"))
            pname = row.get("preferred_name")
            if sid and pname:
                preferred[sid] = pname
                name2id[pname.upper()] = sid

    alias2id = {}           # alias(UPPER) -> set(STRING ids)
    with open_text(aliases_path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            sid = (row.get("#string_protein_id") or row.get("string_protein_id")
                   or row.get("protein_external_id"))
            alias = row.get("alias")
            if sid and alias:
                alias2id.setdefault(alias.upper(), set()).add(sid)
    return preferred, name2id, alias2id


def map_symbol(sym, name2id, alias2id):
    """Prefer preferred_name match, else unique alias match."""
    u = sym.upper()
    if u in name2id:
        return name2id[u], "preferred_name"
    if u in alias2id and len(alias2id[u]) == 1:
        return next(iter(alias2id[u])), "alias_unique"
    if u in alias2id:                       # ambiguous alias -> take any, flag
        return sorted(alias2id[u])[0], "alias_ambiguous"
    return None, "unmapped"


def build_graph(links_path, threshold):
    G = nx.Graph()
    with open_text(links_path) as f:
        header = f.readline()               # protein1 protein2 combined_score (space-sep)
        for line in f:
            p1, p2, score = line.split()
            if int(score) >= threshold:
                G.add_edge(p1, p2)
    return G


def degree_bins(G, min_per_bin=100):
    """Guney-style degree binning: adjacent degrees merged until >=min_per_bin nodes."""
    deg = dict(G.degree())
    by_deg = {}
    for n, d in deg.items():
        by_deg.setdefault(d, []).append(n)
    degrees = sorted(by_deg)
    bins, cur, cur_degs = [], [], []
    for d in degrees:
        cur.extend(by_deg[d]); cur_degs.append(d)
        if len(cur) >= min_per_bin:
            bins.append((cur_degs[0], cur_degs[-1], cur)); cur, cur_degs = [], []
    if cur:
        if bins:
            b0, _, nodes = bins[-1]
            bins[-1] = (b0, cur_degs[-1], nodes + cur)
        else:
            bins.append((cur_degs[0], cur_degs[-1], cur))
    node2bin = {}
    for i, (lo, hi, nodes) in enumerate(bins):
        for n in nodes:
            node2bin[n] = i
    return bins, node2bin, deg


def lcc_size(G, nodes):
    sub = G.subgraph([n for n in nodes if n in G])
    if sub.number_of_nodes() == 0:
        return 0, 0, sub.number_of_edges()
    comps = list(nx.connected_components(sub))
    return (len(max(comps, key=len)), sub.number_of_nodes(), sub.number_of_edges())


def randomize(G, module_nodes, bins, node2bin, n_rand, seed=42):
    """Degree-preserving null: replace each module node with a random node
       from the same degree bin; recompute LCC."""
    rng = random.Random(seed)
    bin_nodes = [b[2] for b in bins]
    obs_lcc, n_in_graph, n_edges = lcc_size(G, module_nodes)
    sizes = np.empty(n_rand, dtype=int)
    mods_in_graph = [n for n in module_nodes if n in G]
    for i in range(n_rand):
        sampled = set()
        for n in mods_in_graph:
            b = node2bin[n]
            pool = bin_nodes[b]
            pick = rng.choice(pool)
            tries = 0
            while pick in sampled and tries < 25:
                pick = rng.choice(pool); tries += 1
            sampled.add(pick)
        sizes[i], _, _ = lcc_size(G, sampled)
    mu, sd = float(sizes.mean()), float(sizes.std(ddof=1) or 1e-9)
    z = (obs_lcc - mu) / sd
    emp_p = float((np.sum(sizes >= obs_lcc) + 1) / (n_rand + 1))
    return dict(observed_lcc=obs_lcc, nodes_in_graph=n_in_graph,
                internal_edges=n_edges, rand_mean=round(mu, 2),
                rand_sd=round(sd, 2), z_score=round(z, 3),
                empirical_p=emp_p, n_rand=n_rand)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--info", required=True)
    ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--score_threshold", type=int, default=400)
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out_prefix", default="D6_P2_2")
    args = ap.parse_args()

    all_syms, core_syms = load_module(args.module)
    print(f"[module] full={len(all_syms)}  core={len(core_syms)}")

    print("[map] loading STRING info/aliases ...")
    preferred, name2id, alias2id = build_symbol_maps(args.info, args.aliases)

    rows, sym2sid = [], {}
    for s in all_syms:
        sid, how = map_symbol(s, name2id, alias2id)
        if sid:
            sym2sid[s] = sid
        rows.append((s, sid or "", how, "Core_seed" if s in core_syms else "Pathway_extension"))
    mapped = sum(1 for _, sid, _, _ in rows if sid)
    print(f"[map] mapped {mapped}/{len(all_syms)} = {mapped/len(all_syms):.1%}")

    print(f"[graph] loading links at score>={args.score_threshold} ...")
    G = build_graph(args.links, args.score_threshold)
    print(f"[graph] nodes={G.number_of_nodes():,}  edges={G.number_of_edges():,}")

    bins, node2bin, deg = degree_bins(G)
    print(f"[null] {len(bins)} degree bins built")

    full_nodes = [sym2sid[s] for s in all_syms if s in sym2sid]
    core_nodes = [sym2sid[s] for s in core_syms if s in sym2sid]
    res_full = randomize(G, full_nodes, bins, node2bin, args.n_rand, seed=42)
    res_core = randomize(G, core_nodes, bins, node2bin, args.n_rand, seed=42)

    # ---- write module v1.2 ----
    v12 = args.out_prefix + "_module_v1_2.tsv"
    lcc_full = set()
    subF = G.subgraph(full_nodes)
    if subF.number_of_nodes():
        lcc_full = max(nx.connected_components(subF), key=len)
    with open(v12, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["approved_symbol", "string_id", "module_tier", "mapping_method",
                    "global_degree", "internal_degree_full", "in_full_lcc"])
        for s, sid, how, tier in rows:
            gd = deg.get(sid, "") if sid else ""
            idg = subF.degree(sid) if sid in subF else ""
            w.writerow([s, sid, tier, how, gd, idg, sid in lcc_full])
    print(f"[out] wrote {v12}")

    # ---- write summary ----
    summ = args.out_prefix + "_connectivity_summary.tsv"
    with open(summ, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["module", "n_genes", "n_mapped_in_graph", "observed_lcc",
                    "internal_edges", "rand_mean_lcc", "rand_sd", "z_score",
                    "empirical_p", "n_rand", "score_threshold"])
        w.writerow(["Full", len(all_syms), res_full["nodes_in_graph"],
                    res_full["observed_lcc"], res_full["internal_edges"],
                    res_full["rand_mean"], res_full["rand_sd"], res_full["z_score"],
                    res_full["empirical_p"], res_full["n_rand"], args.score_threshold])
        w.writerow(["Core_only", len(core_syms), res_core["nodes_in_graph"],
                    res_core["observed_lcc"], res_core["internal_edges"],
                    res_core["rand_mean"], res_core["rand_sd"], res_core["z_score"],
                    res_core["empirical_p"], res_core["n_rand"], args.score_threshold])
    print(f"[out] wrote {summ}")

    print("\n==== P2.2 RESULT ====")
    for name, r in [("Full", res_full), ("Core-only", res_core)]:
        print(f"{name:9s} LCC={r['observed_lcc']:>3}  "
              f"null={r['rand_mean']:.1f}±{r['rand_sd']:.1f}  "
              f"z={r['z_score']:.2f}  p={r['empirical_p']:.4f}")
    print("Interpretation: z>1.6 & p<0.05 => module is a significantly connected "
          "disease module (not random). Compare Full vs Core-only to check whether "
          "connectivity is driven by pathway-extension/hub genes.")


if __name__ == "__main__":
    main()
