#!/usr/bin/env python3
"""
P5 (step 2): does SEMAGLUTIDE reverse the MASH transcriptome?

Drug signature : GSE294630 (CDA-HFD mouse liver), Sema vs CDAA-vehicle log2FC.
Disease signature: P5_MASH_signature.tsv (human NAFLD vs control).
Mouse->human via HGNC HCOP ortholog table.

Reversal = drug pushes disease-UP genes DOWN and disease-DOWN genes UP
=> NEGATIVE correlation between disease log2FC and drug log2FC.
Reported: Spearman r (all shared genes and disease-DEG genes), permutation p,
and directional concordance on the signature.

EXAMPLE:
  python3 P5_reversal.py \
    --drug_matrix GSE294630_processed_file.tsv.gz \
    --ortho human_mouse_hcop_six_column.txt.gz \
    --disease_sig P5_MASH_signature.tsv --out P5_reversal_results
"""
import argparse, gzip, csv, random
import numpy as np
from scipy.stats import spearmanr, ttest_ind

# GSE294630 sample-number -> group (from GEO characteristics)
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
CDAA_VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())


def opent(p):
    return gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drug_matrix", required=True)
    ap.add_argument("--ortho", required=True)
    ap.add_argument("--disease_sig", required=True)
    ap.add_argument("--min_cpm", type=float, default=1.0)
    ap.add_argument("--n_perm", type=int, default=2000)
    ap.add_argument("--out", default="P5_reversal_results")
    a = ap.parse_args()

    # ---- drug matrix ----
    with opent(a.drug_matrix) as f:
        r = csv.reader(f, delimiter="\t")
        header = next(r)
        cols = header[1:]
        si = [i for i, c in enumerate(cols) if c in SEMA]
        vi = [i for i, c in enumerate(cols) if c in CDAA_VEH]
        genes, mat = [], []
        for row in r:
            if not row or not row[0]:
                continue
            vals = row[1:]
            try:
                genes.append(row[0])
                mat.append([float(x) if x not in ("", "NA") else 0.0 for x in vals])
            except ValueError:
                continue
    X = np.array(mat)
    print(f"[drug] {X.shape[0]} genes x {X.shape[1]} samples; Sema n={len(si)}  CDAA-veh n={len(vi)}")

    lib = X.sum(0); lib[lib == 0] = 1
    logcpm = np.log2(X / lib * 1e6 + 1)
    sema = logcpm[:, si]; veh = logcpm[:, vi]
    keep = ((X / lib * 1e6 >= a.min_cpm)[:, si + vi].mean(1) >= 0.5)
    drug_lfc = sema.mean(1) - veh.mean(1)
    _, drug_p = ttest_ind(sema, veh, axis=1, equal_var=False)
    ensmusg = [g.split(".")[0] for g in genes]
    drug = {ensmusg[i]: drug_lfc[i] for i in range(len(genes)) if keep[i]}
    print(f"[drug] {len(drug)} expressed mouse genes; Sema-vs-vehicle log2FC computed")

    # ---- ortholog/annotation map: mouse_ensembl -> human_symbol ----
    # Supports HCOP tables (with header) OR MGI MRK_ENSEMBL.rpt (no header;
    # mouse symbol uppercased to human ortholog symbol).
    m2h = {}
    with opent(a.ortho) as f:
        first = f.readline()
        low = first.lower()
        if "mouse_ensembl_gene" in low or "human_symbol" in low:
            hdr = first.rstrip("\n").split("\t")
            idx = {c.lower(): i for i, c in enumerate(hdr)}
            mi, hi = idx.get("mouse_ensembl_gene"), idx.get("human_symbol")
            for line in f:
                p = line.rstrip("\n").split("\t")
                if mi is not None and hi is not None and len(p) > max(mi, hi):
                    me, hs = p[mi], p[hi]
                    if me and hs and me != "-" and hs != "-":
                        m2h.setdefault(me, hs)
        else:
            def handle(line):
                p = line.rstrip("\n").split("\t")
                if len(p) < 2:
                    return
                sym = p[1]
                ens = next((x for x in p if x.startswith("ENSMUSG")), None)
                if sym and ens:
                    m2h.setdefault(ens, sym.upper())
            handle(first)
            for line in f:
                handle(line)
    print(f"[ortho] {len(m2h)} mouse->human ortholog pairs")

    # human-symbol drug lfc (collapse by mean)
    hdrug = {}
    for me, lfc in drug.items():
        hs = m2h.get(me)
        if hs:
            hdrug.setdefault(hs, []).append(lfc)
    hdrug = {k: float(np.mean(v)) for k, v in hdrug.items()}

    # ---- disease signature ----
    dis, sigdir = {}, {}
    for row in csv.DictReader(open(a.disease_sig, encoding="utf-8"), delimiter="\t"):
        dis[row["gene"]] = float(row["log2FC"])
        sigdir[row["gene"]] = row["direction"]

    shared = [g for g in dis if g in hdrug]
    dv = np.array([dis[g] for g in shared])
    gv = np.array([hdrug[g] for g in shared])
    r_all, p_all = spearmanr(dv, gv)

    sig_genes = [g for g in shared if sigdir[g] in ("up", "down")]
    dvs = np.array([dis[g] for g in sig_genes]); gvs = np.array([hdrug[g] for g in sig_genes])
    r_sig, p_sig = spearmanr(dvs, gvs)

    # permutation p for reversal on signature genes (one-sided: r<0)
    rng = random.Random(0)
    perm = np.empty(a.n_perm)
    idx = list(range(len(gvs)))
    for i in range(a.n_perm):
        rng.shuffle(idx)
        perm[i] = spearmanr(dvs, gvs[idx])[0]
    p_rev = float((np.sum(perm <= r_sig) + 1) / (a.n_perm + 1))

    # directional concordance
    up = [g for g in sig_genes if sigdir[g] == "up"]
    dn = [g for g in sig_genes if sigdir[g] == "down"]
    up_down = np.mean([hdrug[g] < 0 for g in up]) if up else float("nan")
    dn_up = np.mean([hdrug[g] > 0 for g in dn]) if dn else float("nan")

    with open(a.out + "_genes.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene", "disease_log2FC", "disease_dir", "semaglutide_log2FC", "reversed"])
        for g in sorted(sig_genes, key=lambda x: dis[x]):
            rev = (dis[g] > 0 and hdrug[g] < 0) or (dis[g] < 0 and hdrug[g] > 0)
            w.writerow([g, round(dis[g], 3), sigdir[g], round(hdrug[g], 3), rev])
    with open(a.out + "_summary.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["metric", "value"])
        for k, v in [("shared_genes", len(shared)), ("signature_genes", len(sig_genes)),
                     ("spearman_all", round(r_all, 4)), ("p_all", f"{p_all:.2e}"),
                     ("spearman_signature", round(r_sig, 4)), ("p_signature", f"{p_sig:.2e}"),
                     ("reversal_perm_p", round(p_rev, 4)),
                     ("frac_diseaseUP_downByDrug", round(float(up_down), 3)),
                     ("frac_diseaseDOWN_upByDrug", round(float(dn_up), 3))]:
            w.writerow([k, v])

    print(f"\n[out] {a.out}_summary.tsv  /  {a.out}_genes.tsv")
    print("\n==== P5 semaglutide -> MASH reversal ====")
    print(f"shared genes: {len(shared)}   signature genes: {len(sig_genes)}")
    print(f"Spearman(disease, drug) all      = {r_all:+.3f}  (p={p_all:.1e})")
    print(f"Spearman(disease, drug) signature= {r_sig:+.3f}  (p={p_sig:.1e})  perm p(reversal)={p_rev:.4f}")
    print(f"disease-UP genes lowered by sema : {up_down:.0%}")
    print(f"disease-DOWN genes raised by sema: {dn_up:.0%}")
    print("Negative correlation => semaglutide REVERSES the MASH transcriptome.")


if __name__ == "__main__":
    main()
