#!/usr/bin/env python3
"""Functional axis of the multi-drug dissociation panel.
For each drug: functional opposition rho = Spearman(human MASH disease log2FC,
drug-vs-vehicle log2FC) on human disease-signature genes, with a sample-label
permutation p (shuffle drug/vehicle labels, recompute drug log2FC), matching the
semaglutide method. Drug effect is always drug-treated vs vehicle within a MASH model."""
import gzip, csv
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, rankdata

D = str(Path(__file__).resolve().parent) + "/"
NP = 2000; rng = np.random.default_rng(0)
opent = lambda p: gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")

# ---- mouse ENSMUSG -> human symbol (uppercased mouse symbol; same as P5_reversal) ----
m2h = {}
with opent(D + "MRK_ENSEMBL.rpt.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            ens = next((x for x in p if x.startswith("ENSMUSG")), None)
            if p[1] and ens: m2h.setdefault(ens, p[1].upper())

# ---- human MASH disease signature (DESeq2 spectrum) ----
dis, sdir = {}, {}
for row in csv.DictReader(open(D + "P5_MASH_signature_spectrum_DESeq2.tsv", encoding="utf-8"), delimiter="\t"):
    dis[row["gene"]] = float(row["log2FC"]); sdir[row["gene"]] = row["direction"]
SIGSET = {g for g in dis if sdir[g] in ("up", "down")}


def load_counts(path, id_transform):
    """Return (human_symbol -> row index list is handled later) ; here return
    genes(list of human symbol or None), matrix(np genes x samples), colnames."""
    with opent(path) as f:
        rdr = csv.reader(f, delimiter="\t"); hdr = next(rdr)
        cols = hdr[1:]
        gy, mat = [], []
        for r in rdr:
            if not r or not r[0]: continue
            hs = id_transform(r[0])
            gy.append(hs); mat.append(r[1:])
    return gy, cols, mat


results = []

def run(name, drug, path, id_tf, pick_drug, pick_veh):
    genes_hs, cols, mat = load_counts(path, id_tf)
    didx = [i for i, c in enumerate(cols) if pick_drug(c)]
    vidx = [i for i, c in enumerate(cols) if pick_veh(c)]
    pool = didx + vidx; nD = len(didx)
    # subset to ONLY drug+veh columns (avoids non-numeric annotation columns), then log2CPM
    X = np.array([[float(row[j]) if row[j] not in ("", "NA") else 0.0 for j in pool] for row in mat])
    lib = X.sum(0); lib[lib == 0] = 1
    logcpm = np.log2(X / lib * 1e6 + 1)                      # genes x pooled (drug then veh)
    from collections import defaultdict
    rowmap = defaultdict(list)
    for i, hs in enumerate(genes_hs):
        if hs in SIGSET: rowmap[hs].append(i)
    sig = sorted(rowmap)
    if len(sig) < 30:
        print(f"[{drug}] too few signature genes ({len(sig)})"); return
    Csig = np.vstack([logcpm[rowmap[g]].mean(0) for g in sig])   # nsig x pooled
    dvs = np.array([dis[g] for g in sig]); dvr = rankdata(dvs)
    real = Csig[:, :nD].mean(1) - Csig[:, nD:].mean(1)
    rho = spearmanr(dvs, real)[0]
    idx = np.arange(Csig.shape[1]); perm = np.empty(NP)
    for k in range(NP):
        rng.shuffle(idx)
        perm[k] = np.corrcoef(dvr, rankdata(Csig[:, idx[:nD]].mean(1) - Csig[:, idx[nD:]].mean(1)))[0, 1]
    p = float((np.sum(perm <= rho) + 1) / (NP + 1))
    upmask = np.array([sdir[g] == "up" for g in sig])
    up_lower = float((real[upmask] < 0).mean())
    results.append((drug, name, nD, len(vidx), len(sig), round(rho, 3), round(p, 4), round(up_lower, 3)))
    print(f"[{drug:16s}] {name:10s} drug_n={nD} veh_n={len(vidx)} sig={len(sig)} rho={rho:+.3f} sample-p={p:.4f} up-lowered={up_lower:.0%}")

def sfx235(c):
    import re; m = re.search(r'-(\d+)R$', c); return int(m.group(1)) if m else -1
def sfx237(c):
    import re; m = re.search(r'-(\d+)$', c); return int(m.group(1)) if m else -1

ens_strip = lambda g: g.split(".")[0]
m2h_id = lambda g: m2h.get(g.split(".")[0])
m2h_246 = lambda g: m2h.get(g.split("_")[0].split(".")[0])

# Semaglutide (GSE294630): Sema vs CDAA-vehicle — SAME uniform pipeline as the rest
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())
run("GSE294630", "semaglutide", D + "GSE294630_processed_file.tsv.gz", m2h_id,
    lambda c: c in SEMA, lambda c: c in VEH)
# OCA (GSE290235): OCA(17-32) vs HFD(9-16)
run("GSE290235", "obeticholic_acid", D + "GSE290235_merged.counts.samp001-032.tsv.gz", m2h_id,
    lambda c: 17 <= sfx235(c) <= 32, lambda c: 9 <= sfx235(c) <= 16)
# Cenicriviroc (GSE290237): Ce(25-32) vs HFD(9-16)
run("GSE290237", "cenicriviroc", D + "GSE290237_merged.counts.samp001-016_025-040.tsv.txt.gz", m2h_id,
    lambda c: 25 <= sfx237(c) <= 32, lambda c: 9 <= sfx237(c) <= 16)
# Pioglitazone (GSE290237): Pi(33-40) vs HFD(9-16)
run("GSE290237", "pioglitazone", D + "GSE290237_merged.counts.samp001-016_025-040.tsv.txt.gz", m2h_id,
    lambda c: 33 <= sfx237(c) <= 40, lambda c: 9 <= sfx237(c) <= 16)
# Tirzepatide (GSE246221): Tirzepatide vs Vehicle (batch-matched arms)
run("GSE246221", "tirzepatide", D + "GSE246221_rawcounts_allsamples_mouse.txt.gz", m2h_246,
    lambda c: "Tirzepatide" in c, lambda c: "Vehicle" in c)
# Resmetirom (GSE310831): Rem vs Ctrl (per-sample _count columns)
run("GSE310831", "resmetirom", D + "GSE310831_Ctrl-vs-Rem.all.annot.txt.gz", m2h_id,
    lambda c: c.startswith("Rem-") and c.endswith("_count"),
    lambda c: c.startswith("Ctrl-") and c.endswith("_count"))

with open(D + "panel_functional.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["drug", "dataset", "drug_n", "veh_n", "sig_genes", "functional_rho", "sample_label_p", "up_lowered_frac"])
    for r in results: w.writerow(r)
print("[out] panel_functional.tsv")
