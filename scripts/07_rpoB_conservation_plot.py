#!/usr/bin/env python3
"""
07_rpoB_conservation_plot.py   (STEP 7 - figure)
----------------------------
WHAT THIS DOES
    Measures how conserved rpoB is across all M. tuberculosis genomes and plots it.

    1. Reads the rpoB multiple sequence alignment (FASTA, 1,012 sequences in the
       project).
    2. Optionally removes GCA_/GCF_ duplicate copies of the same assembly
       (the project ended with 543 unique assemblies for this analysis).
    3. For each alignment column, checks whether ALL sequences carry the same base.
    4. Plots per-position conservation (fraction of sequences with the majority
       base) and prints the % of fully identical positions
       (project result: 3,388 of 3,519 positions = 96.3%).
    5. Optionally marks guide windows on the plot.

USAGE
    python 07_rpoB_conservation_plot.py --aln rpoB_aligned.fasta \
        --out rpoB_conservation_plot.png --dedupe \
        --mark G5:100-120 --mark G3:300-320

Needs: numpy, matplotlib   (run in a conda env where matplotlib works)
"""
import argparse
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_alignment(path):
    names, seqs, cur = [], [], []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur).upper())
                    cur = []
                names.append(line[1:].split()[0])
            else:
                cur.append(line)
    if cur:
        seqs.append("".join(cur).upper())
    return names, seqs


def dedupe(names, seqs):
    """Keep one sequence per assembly (GCA_/GCF_ pairs share the same number)."""
    seen, keep_n, keep_s = set(), [], []
    for n, s in zip(names, seqs):
        m = re.search(r"GC[AF]_(\d+\.\d+)", n)
        key = m.group(1) if m else n
        if key in seen:
            continue
        seen.add(key)
        keep_n.append(n)
        keep_s.append(s)
    return keep_n, keep_s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln", required=True)
    ap.add_argument("--out", default="rpoB_conservation_plot.png")
    ap.add_argument("--dedupe", action="store_true", help="collapse GCA/GCF duplicates")
    ap.add_argument("--mark", action="append", default=[], help="NAME:start-end (alignment coords, 1-based)")
    a = ap.parse_args()

    names, seqs = read_alignment(a.aln)
    print(f"Sequences in alignment: {len(seqs)}")
    if a.dedupe:
        names, seqs = dedupe(names, seqs)
        print(f"After removing GCA/GCF duplicates: {len(seqs)} unique assemblies")

    L = len(seqs[0])
    assert all(len(s) == L for s in seqs), "sequences are not the same length -> not an alignment"
    arr = np.array([list(s) for s in seqs], dtype="U1")

    cons = np.empty(L)
    identical = np.zeros(L, dtype=bool)
    for j in range(L):
        col = arr[:, j]
        _, counts = np.unique(col, return_counts=True)
        cons[j] = counts.max() / len(col)
        identical[j] = counts.size == 1

    n_id = int(identical.sum())
    print(f"Alignment positions: {L:,}")
    print(f"Fully identical positions: {n_id:,} ({100 * n_id / L:.1f}%)")

    fig, ax = plt.subplots(figsize=(12, 3.5))
    ax.plot(np.arange(1, L + 1), cons, lw=0.8, color="#1f4e79")
    ax.set_ylim(0.9, 1.005)
    ax.set_xlabel("rpoB alignment position (bp)")
    ax.set_ylabel("Conservation\n(fraction with majority base)")
    ax.set_title(f"rpoB conservation across {len(seqs)} M. tuberculosis genomes "
                 f"({100 * n_id / L:.1f}% positions identical)")
    for m in a.mark:
        name, rng = m.split(":")
        s, e = (int(x) for x in rng.split("-"))
        ax.axvspan(s, e, color="#d95f02", alpha=0.35)
        ax.text((s + e) / 2, 1.002, name, ha="center", va="bottom", fontsize=8)
    fig.tight_layout()
    fig.savefig(a.out, dpi=300)
    print(f"Saved {a.out}")


if __name__ == "__main__":
    main()
