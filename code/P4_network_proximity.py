#!/usr/bin/env python3
"""
P4 : Network proximity (Guney et al. 2016) of drug target sets to the
     D6 MASH/NASH disease module, on the STRING physical interactome (LCC).

Measure: closest distance  d_c(T,S) = mean_{t in T} min_{s in S} dist(t,s)
Null    : degree-preserving randomization of the drug target set T
          z = (d_c - mean_null)/sd_null ,  p = P(null <= d_c)  (one-sided, closer)
Negative z & small p => drug targets significantly CLOSER to the MASH module
than random degree-matched proteins => network rationale for repositioning.

EXAMPLE:
  python3 P4_network_proximity.py \
    --module_v14 D6_P2_3b_module_v1_4.tsv \
    --drug_sets P3_drug_targets_mapped.tsv \
    --info 9606.protein.info.v12.0.txt.gz --aliases 9606.protein.aliases.v12.0.txt.gz \
    --links 9606.protein.physical.links.v12.0.txt.gz \
    --n_rand 1000 --out P4_proximity_results.tsv
"""
import argparse, csv, random, importlib.util
import numpy as np
import networkx as nx

_P = importlib.util.spec_from_file_location(
    "p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)


def dist_to_set(G, S):
    SUP = "__DISEASE_SUPERSOURCE__"
    G.add_node(SUP)
    for s in S:
        if s in G:
            G.add_edge(SUP, s)
    d = nx.single_source_shortest_path_length(G, SUP)
    G.remove_node(SUP)
    return {n: v - 1 for n, v in d.items() if n != SUP}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module_v14", required=True)
    ap.add_argument("--drug_sets", required=True)
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out", default="P4_proximity_results.tsv")
    a = ap.parse_args()

    S = [r["string_id"] for r in csv.DictReader(open(a.module_v14, encoding="utf-8"),
                                                delimiter="\t") if r["string_id"]]
    print("[graph] physical PPI ...")
    G = p23.build_physical(a.links, 400)
    lcc = max(nx.connected_components(G), key=len)
    G = G.subgraph(lcc).copy()
    S = [s for s in S if s in G]
    print(f"[graph] interactome LCC nodes={G.number_of_nodes():,}; {len(S)} disease genes in LCC")

    d2S = dist_to_set(G, S)
    bins, node2bin, deg = p23.degree_bins(G)

    def proximity(T, seed=42):
        T = [t for t in T if t in G]
        if not T:
            return None
        dc = float(np.mean([d2S.get(t, np.nan) for t in T]))
        rng = random.Random(seed)
        null = np.empty(a.n_rand)
        for i in range(a.n_rand):
            vals = [d2S.get(rng.choice(bins[node2bin[t]]), np.nan) for t in T]
            null[i] = np.nanmean(vals)
        mu, sd = float(np.nanmean(null)), float(np.nanstd(null, ddof=1) or 1e-9)
        z = (dc - mu) / sd
        p = float((np.sum(null <= dc) + 1) / (a.n_rand + 1))
        return dict(n=len(T), dc=round(dc, 3), zmu=round(mu, 3),
                    z=round(z, 3), p=round(p, 4))

    drug_ids, drug_cls, drug_syms = {}, {}, {}
    for r in csv.DictReader(open(a.drug_sets, encoding="utf-8"), delimiter="\t"):
        if not r.get("string_id"):
            continue
        d = r["drug"]
        drug_ids.setdefault(d, []).append(r["string_id"])
        drug_syms.setdefault(d, []).append(r["target_symbol"])
        drug_cls[d] = r["drug_class"]
    results = []
    for d, ids in drug_ids.items():
        res = proximity(ids)
        if res:
            results.append({"drug": d, "class": drug_cls[d],
                            "targets": ";".join(drug_syms[d]), **res})

    results.sort(key=lambda x: x["z"])
    cols = ["drug", "class", "targets", "n", "dc", "zmu", "z", "p"]
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in results:
            w.writerow({k: r[k] for k in cols})

    print(f"[out] {a.out}\n")
    print("%-18s%-16s%7s%7s%8s%8s  sig" % ("drug", "class", "d_c", "rand", "z", "p"))
    for r in results:
        sig = "**" if (r["z"] < 0 and r["p"] < 0.05) else ""
        print("%-18s%-16s%7s%7s%8s%8s  %s" % (r["drug"], r["class"], r["dc"],
                                              r["zmu"], r["z"], r["p"], sig))
    print("\nz<0 & p<0.05 (**) => significantly closer to MASH module than random.")


if __name__ == "__main__":
    main()
