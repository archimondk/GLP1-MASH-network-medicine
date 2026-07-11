#!/usr/bin/env python3
"""Robustness checks for the structure-function dissociation panel:
 (A) all 6 drugs recomputed with one uniform code path (incl. semaglutide);
 (B) functional rho under 3 human disease signatures (spectrum/NASH/F3-F4) and
     genome-wide (all shared genes, not only signature genes);
 (C) leave-one-drug-out on the panel dissociation Spearman(prox_z_LTO, func_rho)."""
import gzip, csv, re
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import spearmanr

D = str(Path(__file__).resolve().parent) + "/"
opent = lambda p: gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")

m2h = {}
with opent(D + "MRK_ENSEMBL.rpt.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            ens = next((x for x in p if x.startswith("ENSMUSG")), None)
            if p[1] and ens: m2h.setdefault(ens, p[1].upper())

def load_sig(fn):
    dis, sd = {}, {}
    for r in csv.DictReader(open(D + fn, encoding="utf-8"), delimiter="\t"):
        dis[r["gene"]] = float(r["log2FC"]); sd[r["gene"]] = r["direction"]
    return dis, sd
SIGS = {"spectrum": load_sig("P5_MASH_signature_spectrum_DESeq2.tsv"),
        "NASH": load_sig("P5_MASH_signature_NASH_DESeq2.tsv"),
        "F3F4": load_sig("P5_MASH_signature_F3F4_DESeq2.tsv")}

def drug_lfc(path, id_tf, pick_drug, pick_veh):
    with opent(path) as f:
        rdr = csv.reader(f, delimiter="\t"); hdr = next(rdr); cols = hdr[1:]
        gy, mat = [], []
        for r in rdr:
            if not r or not r[0]: continue
            gy.append(id_tf(r[0])); mat.append(r)
    didx = [i for i, c in enumerate(cols) if pick_drug(c)]
    vidx = [i for i, c in enumerate(cols) if pick_veh(c)]
    pool = [i + 1 for i in didx + vidx]; nD = len(didx)
    X = np.array([[float(row[j]) if row[j] not in ("", "NA") else 0.0 for j in pool] for row in mat])
    lib = X.sum(0); lib[lib == 0] = 1
    lc = np.log2(X / lib * 1e6 + 1)
    # collapse to human symbol
    rowmap = defaultdict(list)
    for i, hs in enumerate(gy):
        if hs: rowmap[hs].append(i)
    lfc = {hs: float(lc[idxs, :nD].mean() - lc[idxs, nD:].mean()) if False else
                float(lc[idxs][:, :nD].mean() - lc[idxs][:, nD:].mean()) for hs, idxs in rowmap.items()}
    return lfc

m2h_id = lambda g: m2h.get(g.split(".")[0])
m2h_246 = lambda g: m2h.get(g.split("_")[0].split(".")[0])
s235 = lambda c: (int(re.search(r'-(\d+)R$', c).group(1)) if re.search(r'-(\d+)R$', c) else -1)
s237 = lambda c: (int(re.search(r'-(\d+)$', c).group(1)) if re.search(r'-(\d+)$', c) else -1)
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())

DRUGS = {
 "semaglutide":  (D+"GSE294630_processed_file.tsv.gz", m2h_id, lambda c: c in SEMA, lambda c: c in VEH, "systemic"),
 "tirzepatide":  (D+"GSE246221_rawcounts_allsamples_mouse.txt.gz", m2h_246, lambda c:"Tirzepatide" in c, lambda c:"Vehicle" in c, "systemic"),
 "obeticholic_acid": (D+"GSE290235_merged.counts.samp001-032.tsv.gz", m2h_id, lambda c:17<=s235(c)<=32, lambda c:9<=s235(c)<=16, "direct"),
 "cenicriviroc": (D+"GSE290237_merged.counts.samp001-016_025-040.tsv.txt.gz", m2h_id, lambda c:25<=s237(c)<=32, lambda c:9<=s237(c)<=16, "direct"),
 "pioglitazone": (D+"GSE290237_merged.counts.samp001-016_025-040.tsv.txt.gz", m2h_id, lambda c:33<=s237(c)<=40, lambda c:9<=s237(c)<=16, "direct"),
 "resmetirom":   (D+"GSE310831_Ctrl-vs-Rem.all.annot.txt.gz", m2h_id, lambda c:c.startswith("Rem-") and c.endswith("_count"), lambda c:c.startswith("Ctrl-") and c.endswith("_count"), "direct"),
}
LFC = {d: drug_lfc(v[0], v[1], v[2], v[3]) for d, v in DRUGS.items()}

def func_rho(lfc, dis, sd, signature_only=True):
    if signature_only:
        genes = [g for g in dis if sd[g] in ("up", "down") and g in lfc]
    else:
        genes = [g for g in dis if g in lfc]
    if len(genes) < 30: return None, 0
    return spearmanr([dis[g] for g in genes], [lfc[g] for g in genes])[0], len(genes)

prox = {r["drug"]: float(r["z_LTO"]) for r in csv.DictReader(open(D+"panel_proximity.tsv"), delimiter="\t")}

print("=== (B) functional rho by disease signature (signature genes) + genome-wide (spectrum, all genes) ===")
hdr = f"{'drug':16s}{'class':9s}" + "".join(f"{k:>10s}" for k in SIGS) + f"{'genomewide':>12s}"
print(hdr)
table = {}
for d, v in DRUGS.items():
    cls = v[4]; row = {}
    for k, (dis, sd) in SIGS.items():
        r, n = func_rho(LFC[d], dis, sd, True); row[k] = r
    gw, ng = func_rho(LFC[d], SIGS["spectrum"][0], SIGS["spectrum"][1], False)
    row["genomewide"] = gw; table[d] = (cls, row)
    print(f"{d:16s}{cls:9s}" + "".join(f"{row[k]:+10.3f}" for k in SIGS) + f"{gw:+12.3f}")

print("\n=== (C) panel dissociation Spearman(prox_z_LTO, func_rho) per signature, + leave-one-out ===")
for k in list(SIGS) + ["genomewide"]:
    drugs = [d for d in DRUGS if table[d][1][k] is not None and d in prox]
    xs = np.array([prox[d] for d in drugs]); ys = np.array([table[d][1][k] for d in drugs])
    rho, p = spearmanr(xs, ys)
    loo = []
    for i in range(len(drugs)):
        m = [j for j in range(len(drugs)) if j != i]
        loo.append(spearmanr(xs[m], ys[m])[0])
    print(f"{k:11s} rho={rho:+.2f} p={p:.3f}  LOO range=[{min(loo):+.2f},{max(loo):+.2f}]")

# (A) within-model uniform sub-panel (Ldlr-Leiden GSE290235/237: OCA, CVC, pio)
print("\n=== (A) within-model uniform sub-panel (Ldlr-Leiden): OCA, cenicriviroc, pioglitazone ===")
for d in ["obeticholic_acid", "cenicriviroc", "pioglitazone"]:
    r = table[d][1]["spectrum"]
    print(f"  {d:16s} prox_z_LTO={prox[d]:+.2f}  func_rho(spectrum)={r:+.3f}")
sub = ["obeticholic_acid", "cenicriviroc", "pioglitazone"]
xs = [prox[d] for d in sub]; ys = [table[d][1]["spectrum"] for d in sub]
print(f"  within-model Spearman(prox,func) n=3 = {spearmanr(xs,ys)[0]:+.2f}")

with open(D+"panel_robustness.tsv","w",newline="") as f:
    w=csv.writer(f,delimiter="\t"); w.writerow(["drug","class","rho_spectrum","rho_NASH","rho_F3F4","rho_genomewide"])
    for d in DRUGS:
        c,row=table[d]; w.writerow([d,c,round(row['spectrum'],4),round(row['NASH'],4),round(row['F3F4'],4),round(row['genomewide'],4)])
print("\n[out] panel_robustness.tsv")
