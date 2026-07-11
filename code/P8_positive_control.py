#!/usr/bin/env python3
"""
P8 : Positive-control validation of the network-proximity pipeline.

Question a reviewer will ask: does the proximity method actually recover known
drug-disease biology, or is it noise? Test: run the SAME proximity procedure
(as P4) for known MASH-active drugs (positive) vs unrelated drugs (negative)
against the D6 MASH module. A valid method ranks positives as significantly
closer -> high AUROC separating positive/negative by proximity.

semaglutide is listed separately (positive_indirect): a documented MASH-active
drug that acts indirectly, expected NOT to be network-proximal.

Inputs: P8_validation_drugs.tsv , D6_P2_3b_module_v1_4.tsv , STRING files
Output: P8_validation_results.tsv
"""
import argparse, csv, random, importlib.util
import numpy as np
import networkx as nx

_P = importlib.util.spec_from_file_location(
    "p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)
_P4 = importlib.util.spec_from_file_location("p4", "P4_network_proximity.py")
p4 = importlib.util.module_from_spec(_P4); _P4.loader.exec_module(p4)


def auroc(scores, labels):
    pos = [s for s, l in zip(scores, labels) if l == 1]
    neg = [s for s, l in zip(scores, labels) if l == 0]
    if not pos or not neg:
        return float("nan")
    c = sum((s > t) + 0.5 * (s == t) for s in pos for t in neg)
    return c / (len(pos) * len(neg))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", default="P8_validation_drugs.tsv")
    ap.add_argument("--module_v14", default="D6_P2_3b_module_v1_4.tsv")
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--n_rand", type=int, default=1000)
    ap.add_argument("--out", default="P8_validation_results.tsv")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.drugs, encoding="utf-8"), delimiter="\t"))
    name2id, alias2id = p23.build_symbol_maps(a.info, a.aliases)
    S = [r["string_id"] for r in csv.DictReader(open(a.module_v14, encoding="utf-8"),
                                                delimiter="\t") if r["string_id"]]
    print("[graph] physical PPI (LCC) ...")
    G = p23.build_physical(a.links, 400)
    G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
    S = [s for s in S if s in G]
    d2S = p4.dist_to_set(G, S)
    bins, node2bin, deg = p23.degree_bins(G)

    # group targets per drug
    drug_targets, drug_label = {}, {}
    for r in rows:
        sid = p23.map_symbol(r["target_symbol"], name2id, alias2id)
        if sid and sid in G:
            drug_targets.setdefault(r["drug"], []).append(sid)
        drug_label[r["drug"]] = r["label"]

    def proximity(T, seed=42):
        dc = float(np.mean([d2S.get(t, np.nan) for t in T]))
        rng = random.Random(seed); null = np.empty(a.n_rand)
        for i in range(a.n_rand):
            null[i] = np.nanmean([d2S.get(rng.choice(bins[node2bin[t]]), np.nan) for t in T])
        mu, sd = float(np.nanmean(null)), float(np.nanstd(null, ddof=1) or 1e-9)
        return dc, (dc - mu) / sd, float((np.sum(null <= dc) + 1) / (a.n_rand + 1))

    results = []
    for d, T in drug_targets.items():
        dc, z, p = proximity(T)
        results.append(dict(drug=d, label=drug_label[d], n_targets=len(T),
                            dc=round(dc, 3), z=round(z, 3), p=round(p, 4),
                            proximal=(z < 0 and p < 0.05)))
    results.sort(key=lambda x: x["z"])

    with open(a.out, "w", newline="", encoding="utf-8") as f:
        cols = ["drug", "label", "n_targets", "dc", "z", "p", "proximal"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader()
        for r in results:
            w.writerow(r)

    # AUROC on direct positives vs negatives (exclude the indirect focal drug)
    core = [r for r in results if r["label"] in ("positive_direct", "negative")]
    scores = [-r["z"] for r in core]                       # higher = closer
    labels = [1 if r["label"] == "positive_direct" else 0 for r in core]
    au = auroc(scores, labels)
    npos = sum(labels); nneg = len(labels) - npos
    rec = sum(1 for r in core if r["label"] == "positive_direct" and r["proximal"])
    fp = sum(1 for r in core if r["label"] == "negative" and r["proximal"])

    print(f"[out] {a.out}\n")
    print(f"{'drug':18s}{'label':18s}{'dc':>6}{'z':>8}{'p':>8}  proximal")
    for r in results:
        print(f"{r['drug']:18s}{r['label']:18s}{r['dc']:>6}{r['z']:>8}{r['p']:>8}  "
              f"{'**' if r['proximal'] else ''}")
    print(f"\nAUROC (positive_direct vs negative) = {au:.3f}")
    print(f"known MASH drugs recovered as proximal: {rec}/{npos}   "
          f"false positives among negatives: {fp}/{nneg}")
    print("High AUROC => proximity recovers known MASH pharmacology (method valid).")
    print("semaglutide (positive_indirect) is the documented exception (acts indirectly).")


if __name__ == "__main__":
    main()
