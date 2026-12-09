#!/usr/bin/env python3
"""
03_cas9_candidate_scan.py   (STEP 3)

Scan a reference DNA sequence (e.g. H37Rv rpoB) for SpCas9 guide candidates:
20-nt protospacer followed by an NGG PAM, on BOTH strands.

Coordinates are always reported on the FORWARD strand of the input FASTA
(the reverse-strand hits are converted back), so Start/End always refer to
the same coordinate system.

Extra columns for choosing guides:
  GC_percent                GC content of the 20-nt guide
  Has_TTTT                  True if the guide has TTTT (can stop U6/Pol III transcription)
  Conserved_in_alignment    True if guide+PAM is a fully conserved window from
                            02_conserved_regions.py (needs --conserved)

Example
    python 03_cas9_candidate_scan.py rpoB_reference.fasta \
        --conserved ../results/conserved_rpoB_regions.csv \
        --output ../results/cas9_candidates.csv
"""
import argparse
import csv

GUIDE_LEN = 20
PAM_LEN = 3
COMP = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    """Read the first sequence from a FASTA file."""
    seq, started = [], False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if started:
                    break
                started = True
            else:
                seq.append(line.upper())
    if not seq:
        raise ValueError("No DNA sequence found.")
    return "".join(seq)


def reverse_complement(s):
    return s.translate(COMP)[::-1]


def load_conserved(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {row["Consensus_sequence"] for row in csv.DictReader(fh)}


def scan_strand(seq, strand, ref_len, conserved):
    out = []
    for i in range(len(seq) - GUIDE_LEN - PAM_LEN + 1):
        guide = seq[i:i + GUIDE_LEN]
        pam = seq[i + GUIDE_LEN:i + GUIDE_LEN + PAM_LEN]
        if set(guide + pam) - set("ACGT") or pam[1:] != "GG":
            continue
        if strand == "+":
            start, end = i + 1, i + GUIDE_LEN
            fwd_site = guide + pam
        else:  # position on the forward strand
            start, end = ref_len - i - GUIDE_LEN + 1, ref_len - i
            fwd_site = reverse_complement(guide + pam)
        out.append({
            "Strand": strand, "Guide": guide, "PAM": pam,
            "Start_1based": start, "End_1based": end,
            "GC_percent": round(100.0 * (guide.count("G") + guide.count("C")) / GUIDE_LEN, 1),
            "Has_TTTT": "TTTT" in guide,
            "Conserved_in_alignment": (fwd_site in conserved) if conserved is not None else "NA",
        })
    return out


def main():
    ap = argparse.ArgumentParser(description="Scan DNA for SpCas9 NGG guide candidates.")
    ap.add_argument("fasta", help="Reference DNA FASTA")
    ap.add_argument("--output", default="cas9_candidates.csv")
    ap.add_argument("--conserved", help="CSV from 02_conserved_regions.py (adds the conservation flag)")
    args = ap.parse_args()

    ref = read_fasta(args.fasta)
    if any(b not in "ACGTN" for b in ref):
        raise ValueError("Sequence contains unsupported characters.")
    conserved = load_conserved(args.conserved) if args.conserved else None

    cands = scan_strand(ref, "+", len(ref), conserved) + \
        scan_strand(reverse_complement(ref), "-", len(ref), conserved)
    cands.sort(key=lambda r: (r["Start_1based"], r["Strand"]))
    for n, r in enumerate(cands, 1):
        r["Candidate_ID"] = f"C{n:04d}"

    fields = ["Candidate_ID", "Strand", "Guide", "PAM", "Start_1based", "End_1based",
              "GC_percent", "Has_TTTT", "Conserved_in_alignment"]
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=fields)
        w.writeheader()
        w.writerows(cands)

    print(f"Reference length: {len(ref)} bp")
    print(f"Candidate sites found: {len(cands)}")
    if conserved is not None:
        print(f"  of which in conserved windows: {sum(1 for c in cands if c['Conserved_in_alignment'])}")
    print(f"Results saved to: {args.output}")


if __name__ == "__main__":
    main()
