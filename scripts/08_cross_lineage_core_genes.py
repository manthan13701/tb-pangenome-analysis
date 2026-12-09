#!/usr/bin/env python3
"""
08_cross_lineage_core_genes.py   (STEP 8)

Compares core genes ACROSS lineages, using the per-lineage tables made by
01_core_gene_summary.py.

  * Counts core genes per lineage (and how many are unnamed group_ IDs).
  * Finds NAMED core genes shared by ALL lineages. Unnamed group_ IDs are
    ignored here because they are assigned separately in each Panaroo run and
    cannot be matched across lineages.

Example
    python 08_cross_lineage_core_genes.py \
        --input L1=../results/core_gene_summary_L1.csv \
        --input L2=../results/core_gene_summary_L2.csv \
        ... --out ../results/cross_lineage
"""
import argparse
import csv


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", action="append", required=True, help="LABEL=core_gene_summary.csv")
    ap.add_argument("--out", default="cross_lineage")
    a = ap.parse_args()

    named_core, rows = {}, []
    for item in a.input:
        label, path = item.split("=", 1)
        with open(path, newline="", encoding="utf-8") as fh:
            data = [r for r in csv.DictReader(fh) if r["Core_at_threshold"] == "True"]
        named = {r["Gene"] for r in data if not r["Gene"].startswith("group_")}
        named_core[label] = named
        unnamed = len(data) - len(named)
        rows.append({"lineage": label, "core_genes": len(data), "core_named": len(named),
                     "core_unnamed_group": unnamed,
                     "pct_unnamed": round(100.0 * unnamed / max(len(data), 1), 1)})
        print(f"{label}: {len(data)} core genes ({unnamed} unnamed group_)")

    shared = set.intersection(*named_core.values())
    print(f"\nNamed core genes shared by all {len(named_core)} lineages: {len(shared)}")
    for g in ("rpoB", "katG"):
        print(f"  {g} in shared set: {g in shared}")

    with open(f"{a.out}_per_lineage.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(f"{a.out}_shared_named_core_genes.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene"])
        w.writerows([g] for g in sorted(shared))
    print(f"Wrote {a.out}_per_lineage.csv and {a.out}_shared_named_core_genes.csv")


if __name__ == "__main__":
    main()
