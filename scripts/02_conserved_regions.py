#!/usr/bin/env python3
"""
02_conserved_regions.py   (STEP 2)

Find conserved windows in a multiple sequence alignment (e.g. rpoB MAFFT alignment).

A window is reported when
  * every sequence has A/C/G/T at every position (no gaps / N), and
  * its average per-column identity (% of sequences with the majority base)
    is >= --identity.
Default window = 23 bp = 20-nt guide + 3-nt NGG PAM, so a conserved window is a
site where a guide AND its PAM are present in all genomes.

Output CSV also contains the window's consensus sequence, which
04_cas9_candidate_scan.py uses to flag candidates that sit in conserved sites.

--dedupe removes GCA_/GCF_ duplicates of the same assembly before calculating
identity (so numbers are per unique assembly).

Example
    python 02_conserved_regions.py rpoB_alignment.fasta \
        --output ../results/conserved_rpoB_regions.csv --window 23 --identity 100 --dedupe
"""
import argparse
import csv
import re

import numpy as np


def read_fasta(path):
    names, seqs, cur = [], [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur).upper())
                    cur = []
                names.append(line[1:].split()[0])
            else:
                cur.append(line)
    if cur:
        seqs.append("".join(cur).upper())
    if not seqs:
        raise ValueError("No FASTA sequences found.")
    if len({len(s) for s in seqs}) != 1:
        raise ValueError("Sequences must be aligned and have equal lengths.")
    return names, seqs


def dedupe(names, seqs):
    seen, kn, ks = set(), [], []
    for n, s in zip(names, seqs):
        m = re.search(r"GC[AF]_(\d+\.\d+)", n)
        key = m.group(1) if m else n
        if key not in seen:
            seen.add(key)
            kn.append(n)
            ks.append(s)
    return kn, ks


def main():
    ap = argparse.ArgumentParser(description="Find conserved windows in an aligned FASTA.")
    ap.add_argument("alignment", help="Aligned FASTA file")
    ap.add_argument("--output", default="conserved_regions.csv")
    ap.add_argument("--window", type=int, default=23)
    ap.add_argument("--identity", type=float, default=100.0)
    ap.add_argument("--dedupe", action="store_true", help="collapse GCA/GCF duplicate assemblies")
    args = ap.parse_args()

    if args.window < 1:
        raise ValueError("Window size must be positive.")
    if not 0 < args.identity <= 100:
        raise ValueError("Identity must be between 0 and 100.")

    names, seqs = read_fasta(args.alignment)
    n_before = len(seqs)
    if args.dedupe:
        names, seqs = dedupe(names, seqs)
    N, L = len(seqs), len(seqs[0])

    arr = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(N, L)
    counts = np.vstack([(arr == ord(b)).sum(axis=0) for b in "ACGT"])   # 4 x L
    acgt_total = counts.sum(axis=0)
    valid_col = acgt_total == N                                         # no gap/N in column
    ident_col = np.where(acgt_total > 0, 100.0 * counts.max(axis=0) / np.maximum(acgt_total, 1), 0.0)
    consensus = np.array(list("ACGT"))[counts.argmax(axis=0)]

    cs_valid = np.concatenate([[0], np.cumsum(valid_col)])
    cs_ident = np.concatenate([[0.0], np.cumsum(ident_col)])

    w = args.window
    regions = []
    for start in range(L - w + 1):
        if cs_valid[start + w] - cs_valid[start] != w:
            continue
        avg = (cs_ident[start + w] - cs_ident[start]) / w
        if avg >= args.identity - 1e-9:
            regions.append({
                "Start_alignment_1based": start + 1,
                "End_alignment_1based": start + w,
                "Window_length": w,
                "Average_identity_percent": round(avg, 2),
                "Number_of_sequences": N,
                "Consensus_sequence": "".join(consensus[start:start + w]),
            })

    fields = ["Start_alignment_1based", "End_alignment_1based", "Window_length",
              "Average_identity_percent", "Number_of_sequences", "Consensus_sequence"]
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        wr = csv.DictWriter(out, fieldnames=fields)
        wr.writeheader()
        wr.writerows(regions)

    # number of separate conserved stretches (overlapping windows merged)
    runs = 0
    prev = None
    for r in regions:
        if prev is None or r["Start_alignment_1based"] != prev + 1:
            runs += 1
        prev = r["Start_alignment_1based"]

    print(f"Sequences in file: {n_before}" + (f" -> {N} after removing GCA/GCF duplicates" if args.dedupe else ""))
    print(f"Alignment length: {L}")
    print(f"Conserved windows found: {len(regions)} (in {runs} separate conserved stretches)")
    print(f"Results saved to: {args.output}")


if __name__ == "__main__":
    main()
