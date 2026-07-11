#!/usr/bin/env python3
"""Revision: AUROC bootstrap CI + PR-AUC + permutation p (orig vs leave-target-out);
   and multi-evidence fusion weight-sensitivity for semaglutide."""
import csv, random
import numpy as np

def auroc(sc, lb):
    pos = [s for s, l in zip(sc, lb) if l == 1]; neg = [s for s, l in zip(sc, lb) if l == 0]
    return sum((p > n) + 0.5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg))

def ap(sc, lb):                                   # average precision (PR-AUC)
    order = np.argsort(-np.array(sc)); lb = np.array(lb)[order]
    tp = np.cumsum(lb); prec = tp / (np.arange(len(lb)) + 1)
    rec = tp / lb.sum(); ap = 0.0; prev = 0.0
    for i in range(len(lb)):
        if lb[i] == 1:
            ap += prec[i] * (rec[i] - prev); prev = rec[i]
    return ap

def boot(sc, lb, n=2000, seed=0):
    rng = random.Random(seed); sc = np.array(sc); lb = np.array(lb); idx = np.arange(len(lb)); out = []
    for _ in range(n):
        b = rng.choices(list(idx), k=len(idx))
        if len(set(lb[b])) < 2: continue
        out.append(auroc(sc[b].tolist(), lb[b].tolist()))
    return np.percentile(out, [2.5, 97.5])

def permp(sc, lb, obs, n=5000, seed=0):
    rng = random.Random(seed); lb = list(lb); c = 0
    for _ in range(n):
        s = lb[:]; rng.shuffle(s)
        if auroc(sc, s) >= obs: c += 1
    return (c + 1) / (n + 1)

rows = [r for r in csv.DictReader(open("revision_P8_LTO.tsv"), delimiter="\t") if r["label"] in ("positive_direct", "negative")]
lb = [1 if r["label"] == "positive_direct" else 0 for r in rows]
print("=== AUROC validation statistics (positive_direct vs negative) ===")
res = []
for tag, col in [("original", "z_orig"), ("leave-target-out (PRIMARY)", "z_LTO")]:
    sc = [-float(r[col]) for r in rows]
    au = auroc(sc, lb); lo, hi = boot(sc, lb); pp = permp(sc, lb, au); pr = ap(sc, lb)
    res.append([tag, round(au, 3), f"{lo:.3f}-{hi:.3f}", round(pp, 4), round(pr, 3)])
    print(f"{tag:28} AUROC={au:.3f} (95%CI {lo:.3f}-{hi:.3f})  perm p={pp:.4f}  PR-AUC={pr:.3f}")
with open("revision_auroc_stats.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["analysis", "AUROC", "AUROC_95CI", "perm_p", "PR_AUC"])
    for r in res: w.writerow(r)

print("\n=== fusion weight-sensitivity: semaglutide rank vs reversal weight ===")
P = list(csv.DictReader(open("P7_integrated_scorecard.tsv"), delimiter="\t"))
prox = {r["drug"]: float(r["prox_support"]) for r in P}
rev = {r["drug"]: (float(r["reversal_support"]) if r["reversal_support"] not in ("", None) else None) for r in P}
drugs = list(prox)
outw = []
for wr in [0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]:
    wp = 1 - wr
    score = {d: wp * prox[d] + (wr * rev[d] if rev[d] is not None else 0.0) for d in drugs}
    order = sorted(drugs, key=lambda d: -score[d])
    rank = order.index("semaglutide") + 1
    outw.append([wr, round(score["semaglutide"], 3), f"{rank}/{len(drugs)}"])
    print(f"w_reversal={wr:.1f}  semaglutide score={score['semaglutide']:.3f}  rank={rank}/{len(drugs)}")
with open("revision_fusion_weight_sensitivity.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["w_reversal", "semaglutide_score", "semaglutide_rank"])
    for r in outw: w.writerow(r)
print("\n[out] revision_auroc_stats.tsv / revision_fusion_weight_sensitivity.tsv")
