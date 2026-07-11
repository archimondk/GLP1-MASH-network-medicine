#!/usr/bin/env python3
"""
P5 (step 1) : MASH/NAFLD disease transcriptomic signature from GSE135251.
NAFLD cases vs healthy controls -> per-gene log2FC + BH-FDR -> up/down signature.
This signature is the reference against which drug perturbation profiles are
tested for REVERSAL (negative enrichment) in the next step.
"""
import argparse, csv
import numpy as np
from scipy.stats import ttest_ind

CONTROLS = ["GSM3998216","GSM3998217","GSM3998218","GSM3998220","GSM3998221",
            "GSM3998222","GSM3998223","GSM3998224","GSM3998341","GSM3998342"]


def bh_fdr(p):
    p = np.asarray(p); n = len(p); order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(ranked, 0, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True); ap.add_argument("--genes", required=True)
    ap.add_argument("--samples", required=True); ap.add_argument("--hgnc", required=True)
    ap.add_argument("--min_cpm", type=float, default=1.0)
    ap.add_argument("--min_frac", type=float, default=0.3)
    ap.add_argument("--lfc", type=float, default=1.0)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--out", default="P5_MASH_signature.tsv")
    a = ap.parse_args()

    M = np.load(a.counts)
    ensg = [l for l in open(a.genes).read().split("\n") if l]
    samples = [l for l in open(a.samples).read().split("\n") if l]
    e2s = {}
    for row in csv.DictReader(open(a.hgnc, encoding="utf-8"), delimiter="\t"):
        if row.get("ensembl_gene_id") and row.get("symbol"):
            e2s[row["ensembl_gene_id"].strip()] = row["symbol"].strip()

    # collapse ENSG -> symbol by sum
    sym_counts = {}
    for i, g in enumerate(ensg):
        s = e2s.get(g)
        if s:
            sym_counts[s] = sym_counts.get(s, 0) + M[i]
    syms = sorted(sym_counts)
    C = np.vstack([sym_counts[s] for s in syms]).astype(float)

    lib = C.sum(0); lib[lib == 0] = 1
    cpm = C / lib * 1e6
    keep = (cpm >= a.min_cpm).mean(1) >= a.min_frac
    logcpm = np.log2(cpm + 1)[keep]
    syms = [s for s, k in zip(syms, keep) if k]

    ctrl_idx = [i for i, s in enumerate(samples) if s in set(CONTROLS)]
    case_idx = [i for i in range(len(samples)) if i not in set(ctrl_idx)]
    print(f"[design] cases(NAFLD)={len(case_idx)}  controls={len(ctrl_idx)}  genes={len(syms)}")

    ca, co = logcpm[:, case_idx], logcpm[:, ctrl_idx]
    lfc = ca.mean(1) - co.mean(1)
    t, p = ttest_ind(ca, co, axis=1, equal_var=False)
    p = np.nan_to_num(p, nan=1.0)
    fdr = bh_fdr(p)

    rows = sorted(zip(syms, lfc, p, fdr), key=lambda x: x[1])
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
        for s, l, pp, q in rows:
            d = "up" if (q < a.fdr and l >= a.lfc) else \
                "down" if (q < a.fdr and l <= -a.lfc) else "ns"
            w.writerow([s, round(float(l), 4), f"{pp:.3e}", f"{q:.3e}", d])

    sig = [(s, l) for s, l, pp, q in rows if q < a.fdr and abs(l) >= a.lfc]
    up = [s for s, l in sig if l > 0]; dn = [s for s, l in sig if l < 0]
    print(f"[signature] FDR<{a.fdr} & |log2FC|>={a.lfc}:  UP={len(up)}  DOWN={len(dn)}")
    print("[top UP]  ", ", ".join([s for s, l in sorted(sig, key=lambda x:-x[1])[:12]]))
    print("[top DOWN]", ", ".join([s for s, l in sorted(sig, key=lambda x:x[1])[:12]]))
    print(f"[out] {a.out}")


if __name__ == "__main__":
    main()
