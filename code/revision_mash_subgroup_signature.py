#!/usr/bin/env python3
"""Revision: MASH-specific subgroup signatures from GSE135251 (uses fibrosis staging)."""
import csv
import numpy as np
from scipy.stats import ttest_ind

HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p)
    r = p[o] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(r, 0, 1); return out


def main():
    e2s = {}
    for r in csv.DictReader(open(HGNC, encoding="utf-8"), delimiter="\t"):
        if r.get("ensembl_gene_id") and r.get("symbol"):
            e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
    M = np.load("GSE135251_counts.npy")
    ensg = [l for l in open("GSE135251_genes.txt").read().split("\n") if l]
    samples = [l for l in open("GSE135251_samples.txt").read().split("\n") if l]
    grp = {r["GSM"]: r["group"] for r in csv.DictReader(open("GSE135251_sample_groups.tsv"), delimiter="\t")}
    fib = {r["GSM"]: r["fibrosis_stage"] for r in csv.DictReader(open("GSE135251_sample_groups.tsv"), delimiter="\t")}

    sc = {}
    for i, g in enumerate(ensg):
        s = e2s.get(g)
        if s: sc[s] = sc.get(s, 0) + M[i]
    syms = sorted(sc); C = np.vstack([sc[s] for s in syms]).astype(float)
    lib = C.sum(0); lib[lib == 0] = 1; cpm = C / lib * 1e6
    keep = (cpm >= 1).mean(1) >= 0.3
    logcpm = np.log2(cpm + 1)[keep]; syms = [s for s, k in zip(syms, keep) if k]

    def signature(case_ids, ctrl_ids, out):
        ci = [i for i, s in enumerate(samples) if s in case_ids]
        oi = [i for i, s in enumerate(samples) if s in ctrl_ids]
        ca, co = logcpm[:, ci], logcpm[:, oi]
        lfc = ca.mean(1) - co.mean(1)
        _, p = ttest_ind(ca, co, axis=1, equal_var=False)
        p = np.nan_to_num(p, nan=1.0); q = bh(p)
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
            up = dn = 0
            for s, l, pp, qq in zip(syms, lfc, p, q):
                d = "up" if (qq < 0.05 and l >= 1) else "down" if (qq < 0.05 and l <= -1) else "ns"
                if d == "up": up += 1
                if d == "down": dn += 1
                w.writerow([s, round(float(l), 4), f"{pp:.3e}", f"{qq:.3e}", d])
        print(f"[{out}] cases={len(ci)} ctrls={len(oi)}  UP={up} DOWN={dn}")

    ctrl = {g for g, v in grp.items() if v == "control"}
    nash = {g for g, v in grp.items() if v.startswith("NASH")}
    adv = {g for g in grp if fib[g] in ("3", "4")}
    signature(nash, ctrl, "P5_MASH_signature_NASHvsControl.tsv")
    signature(adv, ctrl, "P5_MASH_signature_F3F4vsControl.tsv")


if __name__ == "__main__":
    main()
