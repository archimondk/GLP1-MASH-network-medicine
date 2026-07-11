#!/usr/bin/env python3
"""Revision: co-expression threshold sweep + sample-source sensitivity (Supp Fig S1)."""
import csv, importlib.util
import numpy as np, networkx as nx
from scipy.stats import rankdata

_P = importlib.util.spec_from_file_location("p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)

MOD = "D6_MASH_NASH_P2_1_QC_results_package/D6_MASH_NASH_disease_module_v1_1_QC_passed.tsv"
HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"
INFO, ALI, LINKS = "9606.protein.info.v12.0.txt.gz", "9606.protein.aliases.v12.0.txt.gz", "9606.protein.physical.links.v12.0.txt.gz"
CONTROLS = set("GSM3998216 GSM3998217 GSM3998218 GSM3998220 GSM3998221 GSM3998222 GSM3998223 GSM3998224 GSM3998341 GSM3998342".split())


def ens2sym(p):
    m = {}
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        if r.get("ensembl_gene_id") and r.get("symbol"):
            m[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
    return m


def build_corr(sample_mask, syms_all, logcpm_all, topn=4000, module_idx=None):
    sub = logcpm_all[:, sample_mask]
    var = sub.var(1); order = np.argsort(var)[::-1]
    sel = sorted(set(order[:topn].tolist()) | set(module_idx))
    X = sub[sel]
    R = np.vstack([rankdata(r) for r in X]); Rc = R - R.mean(1, keepdims=True)
    nrm = np.sqrt((Rc**2).sum(1, keepdims=True)); nrm[nrm == 0] = 1e-9
    C = (Rc @ Rc.T) / (nrm @ nrm.T)
    return sel, C


def main():
    alls, core = p23.load_module(MOD)
    name2id, alias2id = p23.build_symbol_maps(INFO, ALI)
    sym2sid = {s: p23.map_symbol(s, name2id, alias2id) for s in alls}
    sym2sid = {s: v for s, v in sym2sid.items() if v}
    full_ids = [sym2sid[s] for s in alls if s in sym2sid]
    core_ids = [sym2sid[s] for s in core if s in sym2sid]

    M = np.load("GSE135251_counts.npy")
    ensg = [l for l in open("GSE135251_genes.txt").read().split("\n") if l]
    samples = [l for l in open("GSE135251_samples.txt").read().split("\n") if l]
    e2s = ens2sym(HGNC)
    sc = {}
    for i, g in enumerate(ensg):
        s = e2s.get(g)
        if s: sc[s] = sc.get(s, 0) + M[i]
    syms = sorted(sc); C = np.vstack([sc[s] for s in syms]).astype(float)
    lib = C.sum(0); lib[lib == 0] = 1; cpm = C / lib * 1e6
    keep = (cpm >= 1).mean(1) >= 0.5
    logcpm = np.log2(cpm + 1)[keep]; syms = [s for s, k in zip(syms, keep) if k]
    sidx = {s: i for i, s in enumerate(syms)}
    mod_idx = [sidx[s] for s in alls if s in sidx]

    G = p23.build_physical(LINKS, 400)
    print(f"[graph] PPI {G.number_of_nodes()} nodes")

    scen = {"all": np.ones(len(samples), bool),
            "disease_only": np.array([s not in CONTROLS for s in samples])}
    results = []
    for sname, mask in scen.items():
        sel, Corr = build_corr(mask, syms, logcpm, module_idx=mod_idx)
        sel_syms = [syms[i] for i in sel]
        sel_sid = {s: p23.map_symbol(s, name2id, alias2id) for s in sel_syms}
        iu = np.triu_indices(len(sel_syms), k=1)
        for thr in ([0.6, 0.65, 0.7, 0.75] if sname == "all" else [0.7]):
            Gi = G.copy(); mask_e = np.abs(Corr[iu]) >= thr
            ei, ej = iu[0][mask_e], iu[1][mask_e]; added = 0
            for i, j in zip(ei.tolist(), ej.tolist()):
                si, sj = sel_sid.get(sel_syms[i]), sel_sid.get(sel_syms[j])
                if si and sj: Gi.add_edge(si, sj); added += 1
            b, n2, _ = p23.degree_bins(Gi)
            rf = p23.null_test(Gi, full_ids, b, n2, 300)
            rc = p23.null_test(Gi, core_ids, b, n2, 300)
            subI = Gi.subgraph(full_ids)
            lcc = max(nx.connected_components(subI), key=len) if subI.number_of_nodes() else set()
            cin = sum(1 for cid in core_ids if cid in lcc)
            results.append([sname, thr, added, rf["lcc"], rf["z"], rf["p"], rc["lcc"], rc["z"], rc["p"], f"{cin}/26"])
            print(f"{sname:13} r>={thr}  edges={added:>7}  FullLCC={rf['lcc']:>3} (p={rf['p']:.3f})  "
                  f"CoreLCC={rc['lcc']:>2} z={rc['z']:.2f} p={rc['p']:.3f}  core_in_LCC={cin}/26")

    with open("revision_coexpr_sweep.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["samples", "r_threshold", "coexpr_edges", "full_LCC", "full_z", "full_p", "core_LCC", "core_z", "core_p", "core_in_LCC"])
        for r in results: w.writerow(r)
    print("[out] revision_coexpr_sweep.tsv")


if __name__ == "__main__":
    main()
