#!/usr/bin/env python3
"""
P3 : map curated drug targets to STRING v12 and build drug-target modules
ready for P4 network-proximity analysis.

Outputs:
  <prefix>_mapped.tsv       per (drug,target) with string_id + global PPI degree
  <prefix>_drug_sets.tsv    per drug: mapped target STRING ids (direct set)
  prints mapping QC + per-drug target counts

EXAMPLE:
  python3 P3_map_drug_targets.py \
    --seed P3_drug_target_seed.tsv \
    --info 9606.protein.info.v12.0.txt.gz --aliases 9606.protein.aliases.v12.0.txt.gz \
    --links 9606.protein.physical.links.v12.0.txt.gz --out_prefix P3_drug_targets
"""
import argparse, csv, importlib.util

_P = importlib.util.spec_from_file_location(
    "p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", required=True)
    ap.add_argument("--info", required=True); ap.add_argument("--aliases", required=True)
    ap.add_argument("--links", required=True)
    ap.add_argument("--out_prefix", default="P3_drug_targets")
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.seed, encoding="utf-8"), delimiter="\t"))
    name2id, alias2id = p23.build_symbol_maps(a.info, a.aliases)
    print("[graph] physical PPI (for target degree) ...")
    G = p23.build_physical(a.links, 400)
    deg = dict(G.degree())

    mapped_rows, unmapped = [], []
    for r in rows:
        sym = r["target_symbol"].strip()
        sid = p23.map_symbol(sym, name2id, alias2id)
        if not sid:
            unmapped.append(sym)
        gd = deg.get(sid, 0) if sid else ""
        mapped_rows.append({**r, "string_id": sid or "", "global_degree": gd,
                            "in_ppi": bool(sid and sid in G)})

    with open(a.out_prefix + "_mapped.tsv", "w", newline="", encoding="utf-8") as f:
        cols = ["drug", "drug_class", "target_symbol", "target_role", "target_set",
                "string_id", "global_degree", "in_ppi", "evidence_note"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader()
        for r in mapped_rows:
            w.writerow({k: r.get(k, "") for k in cols})

    # per-drug DIRECT target sets (for P4 proximity)
    drug_sets = {}
    for r in mapped_rows:
        if r["target_set"] == "direct" and r["string_id"]:
            drug_sets.setdefault(r["drug"], []).append((r["target_symbol"], r["string_id"]))
    with open(a.out_prefix + "_drug_sets.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["drug", "drug_class", "n_targets", "target_symbols", "target_string_ids"])
        cls = {r["drug"]: r["drug_class"] for r in mapped_rows}
        for d, ts in sorted(drug_sets.items()):
            syms = ";".join(t[0] for t in ts); ids = ";".join(t[1] for t in ts)
            w.writerow([d, cls[d], len(ts), syms, ids])

    n = len(mapped_rows); m = sum(1 for r in mapped_rows if r["string_id"])
    print(f"[map] {m}/{n} target rows mapped to STRING ({m/n:.0%})")
    if unmapped:
        print("[map] UNMAPPED:", sorted(set(unmapped)))
    print(f"[out] {a.out_prefix}_mapped.tsv  /  {a.out_prefix}_drug_sets.tsv")
    print("\n=== per-drug DIRECT target sets (P4-ready) ===")
    for d, ts in sorted(drug_sets.items()):
        degs = [str(deg.get(t[1], 0)) for t in ts]
        print(f"{d:16s} {','.join(t[0] for t in ts):20s} deg=[{','.join(degs)}]")


if __name__ == "__main__":
    main()
