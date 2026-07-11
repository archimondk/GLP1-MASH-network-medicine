#!/usr/bin/env python3
"""
Revision: LEAVE-DRUG-TARGET-OUT network proximity.

Circularity check requested by reviewers: some drug targets (e.g., PPARG, INSR,
NR1H4, SCD, ACACA, CCR2) are themselves members of the MASH module, so their
proximity distance is trivially 0. Here we recompute proximity after removing
each drug's OWN target(s) from the disease module before computing distances,
for both the main drug panel (P4) and the positive/negative controls (P8).
GLP-1/GIP receptors are NOT module members, so the focal result is unaffected.
"""
import argparse, csv, random, importlib.util
import numpy as np
import networkx as nx

_P = importlib.util.spec_from_file_location("p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)
_P4 = importlib.util.spec_from_file_location("p4", "P4_network_proximity.py")
p4 = importlib.util.module_from_spec(_P4); _P4.loader.exec_module(p4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", required=True)          # cols: drug,target_symbol[,label]
    ap.add_argument("--module_v14", default="D6_P2_3b_module_v1_4.tsv")
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    name2id, alias2id = p23.build_symbol_maps(a.info, a.aliases)
    Sset = set(r["string_id"] for r in csv.DictReader(open(a.module_v14, encoding="utf-8"), delimiter="\t") if r["string_id"])
    G = p23.build_physical(a.links, 400)
    G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
    Sset = {s for s in Sset if s in G}
    bins, node2bin, deg = p23.degree_bins(G)
    dfull = p4.dist_to_set(G, list(Sset))
    dcache = {frozenset(): dfull}

    rows = list(csv.DictReader(open(a.drugs, encoding="utf-8"), delimiter="\t"))
    drug_t, drug_lab = {}, {}
    for r in rows:
        sid = p23.map_symbol(r["target_symbol"], name2id, alias2id)
        if sid and sid in G:
            drug_t.setdefault(r["drug"], set()).add(sid)
        drug_lab[r["drug"]] = r.get("label", "")

    def dist_for(removed):
        key = frozenset(removed)
        if key not in dcache:
            dcache[key] = p4.dist_to_set(G, list(Sset - removed))
        return dcache[key]

    def prox(T, d2S, seed=42):
        T = [t for t in T]
        dc = float(np.mean([d2S.get(t, np.nan) for t in T]))
        rng = random.Random(seed); null = np.empty(a.n_rand)
        for i in range(a.n_rand):
            null[i] = np.nanmean([d2S.get(rng.choice(bins[node2bin[t]]), np.nan) for t in T])
        mu, sd = float(np.nanmean(null)), float(np.nanstd(null, ddof=1) or 1e-9)
        return round(dc, 3), round((dc - mu) / sd, 3), round(float((np.sum(null <= dc) + 1) / (a.n_rand + 1)), 4)

    out = []
    for d, T in drug_t.items():
        in_mod = T & Sset
        # original: full module
        dc0, z0, p0 = prox(list(T), dfull)
        # leave-target-out: remove this drug's targets from module
        d2 = dist_for(T)
        dc1, z1, p1 = prox(list(T), d2)
        out.append(dict(drug=d, label=drug_lab[d], targets_in_module=";".join(sorted(in_mod)) or "-",
                        dc_orig=dc0, z_orig=z0, p_orig=p0, dc_LTO=dc1, z_LTO=z1, p_LTO=p1))

    out.sort(key=lambda x: x["z_LTO"])
    cols = ["drug", "label", "targets_in_module", "dc_orig", "z_orig", "p_orig", "dc_LTO", "z_LTO", "p_LTO"]
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader()
        for r in out:
            w.writerow(r)
    print("[out]", a.out)
    print(f"{'drug':16}{'z_orig':>8}{'p_orig':>8}{'z_LTO':>8}{'p_LTO':>8}  targets_in_module")
    for r in out:
        print(f"{r['drug']:16}{r['z_orig']:>8}{r['p_orig']:>8}{r['z_LTO']:>8}{r['p_LTO']:>8}  {r['targets_in_module']}")


if __name__ == "__main__":
    main()
