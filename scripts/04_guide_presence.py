#!/usr/bin/env python3
"""
04_guide_presence.py   (STEP 4)
--------------------
WHAT THIS DOES
    Checks whether each candidate CRISPR guide (G1, G2, G3, G5, B1, B2) for rpoB
    is present in every M. tuberculosis genome, grouped by lineage folder
    (lineage1..lineage7 + animal_strains/M. bovis).

    - Looks for the 20-nt protospacer on both strands (exact match).
    - Also checks that an NGG PAM sits next to the hit (SpCas9).
    - GCA_/GCF_ copies of the same assembly are the same genome, so the script
      counts "unique assemblies" separately from "files". (This is why 1,116
      files collapsed to ~599 unique assemblies in the project.)

INPUT
    --guides   TSV/CSV with two columns: guide_name <tab> 20-nt sequence
    --root     folder that contains lineage1..lineage7 and animal_strains
    --out      output prefix (writes <out>_per_file.csv and <out>_summary.csv)

USAGE
    python 04_guide_presence.py --guides guides.tsv \
        --root ~/pangenome_project/tb_project --out guide_presence
"""
import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

COMP = str.maketrans("ACGTN", "TGCAN")
EXTS = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta_seq(path):
    """Return all contigs of a (possibly gzipped) FASTA as a list of upper-case strings."""
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs, cur = [], []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.strip().upper())
    if cur:
        seqs.append("".join(cur))
    return seqs


def accession_core(name):
    """GCA_000277735.2 and GCF_000277735.2 -> '000277735.2' (same assembly)."""
    m = re.search(r"GC[AF]_(\d+\.\d+)", name)
    return m.group(1) if m else name


def find_hit(contigs, guide):
    """Return (present, with_pam) for a guide on either strand."""
    rc = revcomp(guide)
    present, with_pam = False, False
    for c in contigs:
        # forward strand: guide followed by NGG
        i = c.find(guide)
        while i != -1:
            present = True
            pam = c[i + 20:i + 23]
            if len(pam) == 3 and pam[1:] == "GG":
                with_pam = True
            i = c.find(guide, i + 1)
        # reverse strand: CCN precedes revcomp(guide)
        i = c.find(rc)
        while i != -1:
            present = True
            pam = c[i - 3:i] if i >= 3 else ""
            if len(pam) == 3 and pam[:2] == "CC":
                with_pam = True
            i = c.find(rc, i + 1)
    return present, with_pam


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--guides", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", default="guide_presence")
    a = ap.parse_args()

    guides = {}
    with open(a.guides) as fh:
        text = fh.read().replace(",", "\t")
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and re.fullmatch(r"[ACGTacgt]{20}", parts[1].strip()):
            guides[parts[0].strip()] = parts[1].strip().upper()
    print(f"Loaded {len(guides)} guides: {', '.join(guides)}")

    root = Path(a.root)
    folders = sorted([p for p in root.iterdir()
                      if p.is_dir() and (p.name.startswith("lineage") or p.name == "animal_strains")])

    per_file_rows = []
    # summary[folder][guide] -> set of unique assemblies with the guide
    present_sets = defaultdict(lambda: defaultdict(set))
    all_sets = defaultdict(set)
    file_counts = defaultdict(int)

    for folder in folders:
        files = [f for f in folder.rglob("*") if f.name.endswith(EXTS)]
        if not files:
            print(f"[skip] {folder.name}: no genome files (empty folder)")
            continue
        for f in files:
            uid = accession_core(f.name)
            file_counts[folder.name] += 1
            all_sets[folder.name].add(uid)
            contigs = read_fasta_seq(f)
            row = {"folder": folder.name, "file": f.name, "assembly": uid}
            for g, seq in guides.items():
                present, pam = find_hit(contigs, seq)
                row[g] = int(present and pam)
                if present and pam:
                    present_sets[folder.name][g].add(uid)
            per_file_rows.append(row)
        print(f"{folder.name}: {file_counts[folder.name]} files, {len(all_sets[folder.name])} unique assemblies")

    with open(f"{a.out}_per_file.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["folder", "file", "assembly"] + list(guides))
        w.writeheader()
        w.writerows(per_file_rows)

    with open(f"{a.out}_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["folder", "files", "unique_assemblies"] + [f"{g}_present" for g in guides])
        for folder in all_sets:
            w.writerow([folder, file_counts[folder], len(all_sets[folder])] +
                       [len(present_sets[folder][g]) for g in guides])

    tot_files = sum(file_counts.values())
    tot_unique = len(set().union(*all_sets.values())) if all_sets else 0
    print(f"\nTOTAL: {tot_files} files, {tot_unique} unique assemblies")
    print(f"Wrote {a.out}_per_file.csv and {a.out}_summary.csv")


if __name__ == "__main__":
    main()
