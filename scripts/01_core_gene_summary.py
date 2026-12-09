#!/usr/bin/env python3
"""
01_core_gene_summary.py   (STEP 1 - run once per lineage)

Summarize gene presence/absence from a Panaroo run for ONE lineage.

For every gene it reports in how many genomes it is present, the percentage,
whether it is "core" at the chosen threshold, and whether it has a real gene
name (Panaroo gives unnamed genes IDs starting with "group_").

Input : Panaroo gene_presence_absence.csv
Output: CSV with one row per gene (used later by 08_cross_lineage_core_genes.py)

Notes
  * Default threshold is 99% (Panaroo's own definition of "core").
    Use --threshold 100 for strict core.
  * --dedupe collapses GCA_/GCF_ copies of the same assembly into ONE genome
    (a gene counts as present if either copy has it). Use this to report
    numbers per unique assembly.

Example
    python 01_core_gene_summary.py pangenome_results_lineage1/gene_presence_absence.csv \
        --output ../results/core_gene_summary_L1.csv --threshold 99
"""
import argparse
import csv
import re

METADATA_COLUMNS = {
    "Gene", "Non-unique Gene name", "Annotation", "No. isolates", "No. sequences",
    "Avg sequences per isolate", "Genome Fragment", "Order within Fragment", "QC",
    "Min group size nuc", "Max group size nuc", "Avg group size nuc",
}


def accession_core(name):
    """GCA_000277735.2 and GCF_000277735.2 -> '000277735.2' (same assembly)."""
    m = re.search(r"GC[AF]_(\d+\.\d+)", name)
    return m.group(1) if m else name


def main():
    ap = argparse.ArgumentParser(description="Summarize core and accessory genes from Panaroo.")
    ap.add_argument("input", help="Panaroo gene_presence_absence.csv")
    ap.add_argument("--output", default="core_gene_summary.csv")
    ap.add_argument("--threshold", type=float, default=99.0,
                    help="minimum %% of genomes containing a gene to call it core (default 99)")
    ap.add_argument("--dedupe", action="store_true", help="collapse GCA/GCF duplicate assemblies")
    args = ap.parse_args()

    with open(args.input, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise ValueError("Input CSV has no header.")
        genome_columns = [c for c in reader.fieldnames if c not in METADATA_COLUMNS]
        if not genome_columns:
            raise ValueError("No genome columns found in Panaroo table.")

        groups = {}
        for col in genome_columns:
            key = accession_core(col) if args.dedupe else col
            groups.setdefault(key, []).append(col)
        total = len(groups)

        results = []
        for row in reader:
            gene = (row.get("Gene") or "").strip()
            if not gene:
                continue
            present = sum(1 for cols in groups.values()
                          if any((row.get(c) or "").strip() for c in cols))
            pct = 100.0 * present / total
            results.append({
                "Gene": gene,
                "Annotation": row.get("Annotation", ""),
                "Is_named": not gene.startswith("group_"),
                "Genomes_present": present,
                "Total_genomes": total,
                "Presence_percentage": round(pct, 2),
                "Core_at_threshold": pct >= args.threshold,
            })

    fields = ["Gene", "Annotation", "Is_named", "Genomes_present",
              "Total_genomes", "Presence_percentage", "Core_at_threshold"]
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, fieldnames=fields)
        w.writeheader()
        w.writerows(results)

    core = [r for r in results if r["Core_at_threshold"]]
    named_core = [r for r in core if r["Is_named"]]
    print(f"Genomes counted: {total}" + (" (unique assemblies)" if args.dedupe else ""))
    print(f"Genes analyzed: {len(results)}")
    print(f"Core genes (>= {args.threshold}%): {len(core)}  | named: {len(named_core)}  | unnamed group_: {len(core) - len(named_core)}")
    print(f"Summary saved to: {args.output}")


if __name__ == "__main__":
    main()
