#!/usr/bin/env python3
"""
06_final_guide_table.py   (STEP 6)

Builds the FINAL GUIDE TABLE by merging everything known about each chosen guide:

  guides.tsv                  guide name + 20-nt sequence (G1, G2, G3, G5, B1, B2)
  guide_presence_summary.csv  from 04_guide_presence.py (presence in unique assemblies)
  offtargets.csv              from 05_offtarget_check.py (H37Rv, NGG, <=3 mismatches)
  crispor_scores.csv          CRISPOR scores typed in by hand (MIT, CFD, Doench16, ...)
                              first column must be 'guide'; every other column is copied as-is

Output: one row per guide -> the main result table of the project.

Example
    python 06_final_guide_table.py --guides ../data/guides.tsv \
        --presence ../results/guide_presence_summary.csv \
        --offtargets ../results/offtargets.csv \
        --crispor ../data/crispor_scores.csv \
        --out ../results/final_guide_table.csv
"""
import argparse
import csv
import re
from collections import defaultdict


def read_guides(path):
    guides = {}
    with open(path) as fh:
        for line in fh.read().replace(",", "\t").splitlines():
            p = line.split("\t")
            if len(p) >= 2 and re.fullmatch(r"[ACGTacgt]{20}", p[1].strip()):
                guides[p[0].strip()] = p[1].strip().upper()
    return guides


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--guides", required=True)
    ap.add_argument("--presence")
    ap.add_argument("--offtargets")
    ap.add_argument("--crispor")
    ap.add_argument("--out", default="final_guide_table.csv")
    a = ap.parse_args()

    guides = read_guides(a.guides)
    rows = {g: {"Guide": g, "Sequence": s} for g, s in guides.items()}
    extra_cols = []

    if a.presence:
        with open(a.presence, newline="") as fh:
            data = list(csv.DictReader(fh))
        for g in guides:
            present = sum(int(r.get(f"{g}_present", 0) or 0) for r in data)
            unique = sum(int(r["unique_assemblies"]) for r in data)
            missing = [r["folder"] for r in data if int(r.get(f"{g}_present", 0) or 0) < int(r["unique_assemblies"])]
            rows[g]["Unique_assemblies_with_guide"] = present
            rows[g]["Unique_assemblies_total"] = unique
            rows[g]["Presence_percent"] = round(100.0 * present / unique, 2) if unique else ""
            rows[g]["Folders_not_100pct"] = ";".join(missing)
        extra_cols += ["Unique_assemblies_with_guide", "Unique_assemblies_total",
                       "Presence_percent", "Folders_not_100pct"]

    if a.offtargets:
        n_off, min_mm = defaultdict(int), {}
        with open(a.offtargets, newline="") as fh:
            for r in csv.DictReader(fh):
                mm = int(r["mismatches"])
                if mm > 0:   # mm == 0 is the on-target site itself
                    n_off[r["guide"]] += 1
                    min_mm[r["guide"]] = min(mm, min_mm.get(r["guide"], 99))
        for g in guides:
            rows[g]["OffTarget_sites_script_le3mm"] = n_off.get(g, 0)
            rows[g]["Fewest_mismatches_offtarget"] = min_mm.get(g, "")
        extra_cols += ["OffTarget_sites_script_le3mm", "Fewest_mismatches_offtarget"]

    if a.crispor:
        with open(a.crispor, newline="") as fh:
            rd = csv.DictReader(fh)
            cols = [c for c in rd.fieldnames if c != "guide"]
            for r in rd:
                if r["guide"] in rows:
                    for c in cols:
                        rows[r["guide"]][f"CRISPOR_{c}"] = r[c]
        extra_cols += [f"CRISPOR_{c}" for c in cols]

    fields = ["Guide", "Sequence"] + extra_cols
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows[g] for g in sorted(rows))
    print(f"Wrote {a.out} ({len(rows)} guides)")
    print(",".join(fields))
    for g in sorted(rows):
        print(",".join(str(rows[g].get(f, "")) for f in fields))


if __name__ == "__main__":
    main()
