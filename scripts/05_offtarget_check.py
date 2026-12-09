#!/usr/bin/env python3
"""
05_offtarget_check.py   (STEP 5)
---------------------
WHAT THIS DOES
    Off-target check of the candidate rpoB guides against the H37Rv reference
    genome. For every guide it scans both strands of the genome for 20-nt sites
    that have an NGG PAM and <= N mismatches (default 3), and lists them.

    In the project, this was used to cross-check CRISPOR: off-target counts from
    this script matched CRISPOR for all six guides (B2 had a 3-mismatch site).

INPUT
    --guides  TSV/CSV: guide_name <tab> 20-nt sequence
    --genome  H37Rv FASTA (e.g. GCA_000277735.2 genome)
    --max_mm  max mismatches to report (default 3)

USAGE
    python 05_offtarget_check.py --guides guides.tsv --genome H37Rv.fna --out offtargets.csv

Note: the exact on-target site (0 mismatches) is reported too -- subtract it
when you count "off-targets".
"""
import argparse
import csv
import re

import numpy as np

COMP = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def revcomp(s):
    return s.translate(COMP)[::-1]


def scan(genome, guide, max_mm, strand):
    """Return list of (position_1based_on_forward_strand, strand, mismatches, site, pam)."""
    g = np.frombuffer(genome.encode(), dtype=np.uint8)
    gd = np.frombuffer(guide.encode(), dtype=np.uint8)
    n = len(g)
    # candidate PAM positions: site occupies [i, i+20), PAM [i+20, i+23) must be NGG
    idx = np.arange(0, n - 22)
    pam_ok = (g[idx + 21] == ord("G")) & (g[idx + 22] == ord("G"))
    idx = idx[pam_ok]
    if idx.size == 0:
        return []
    win = g[idx[:, None] + np.arange(20)[None, :]]
    mm = (win != gd[None, :]).sum(axis=1)
    keep = mm <= max_mm
    hits = []
    for i, m in zip(idx[keep], mm[keep]):
        site = genome[i:i + 20]
        pam = genome[i + 20:i + 23]
        if strand == "+":
            pos = i + 1
        else:  # position on the forward strand of the original genome
            pos = n - (i + 20) + 1
        hits.append((int(pos), strand, int(m), site, pam))
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--guides", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--max_mm", type=int, default=3)
    ap.add_argument("--out", default="offtargets.csv")
    a = ap.parse_args()

    guides = {}
    with open(a.guides) as fh:
        for line in fh.read().replace(",", "\t").splitlines():
            p = line.split("\t")
            if len(p) >= 2 and re.fullmatch(r"[ACGTacgt]{20}", p[1].strip()):
                guides[p[0].strip()] = p[1].strip().upper()

    genome = read_fasta(a.genome)
    genome_rc = revcomp(genome)
    print(f"Genome length: {len(genome):,} bp | guides: {len(guides)}")

    rows = []
    for name, seq in guides.items():
        hits = scan(genome, seq, a.max_mm, "+") + scan(genome_rc, seq, a.max_mm, "-")
        hits.sort(key=lambda h: h[2])
        n_off = sum(1 for h in hits if h[2] > 0)
        print(f"{name}: {len(hits)} sites (<= {a.max_mm} mm), {n_off} off-target sites")
        for pos, strand, mm, site, pam in hits:
            rows.append([name, pos, strand, mm, site, pam])

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["guide", "position", "strand", "mismatches", "site", "pam"])
        w.writerows(rows)
    print(f"Wrote {a.out}")


if __name__ == "__main__":
    main()
