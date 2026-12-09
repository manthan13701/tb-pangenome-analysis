# TB Pangenome Analysis and rpoB CRISPR Guide Design

Pangenome analysis of *Mycobacterium tuberculosis* (lineages 1-7) plus animal strains (*M. bovis*),
followed by design and evaluation of SpCas9 guides targeting **rpoB**.

## Methodology (run order)

| Step | Script | What it does | Output |
|------|--------|--------------|--------|
| 0 | *(external)* | Genomes downloaded per lineage; pangenome per lineage with **Panaroo**; trees with **FastTree**; rpoB aligned with **MAFFT** | `gene_presence_absence.csv`, alignment, `.nwk` trees |
| 1 | `01_core_gene_summary.py` | Core / accessory genes for one lineage (default core = 99%; `--dedupe` counts unique assemblies) | `core_gene_summary_Lx.csv` |
| 2 | `02_conserved_regions.py` | Finds fully conserved 23-bp windows (20-nt guide + NGG) in the rpoB alignment | `conserved_rpoB_regions.csv` |
| 3 | `03_cas9_candidate_scan.py` | Lists all SpCas9 NGG guide candidates on both strands of H37Rv rpoB, flags those in conserved windows, GC%, TTTT | `cas9_candidates.csv` |
|   | *(manual)* | Pick candidate guides (G1, G2, G3, G5, B1, B2) and put them in `data/guides.tsv` | |
| 4 | `04_guide_presence.py` | Checks each guide (+ PAM) in every genome; counts unique assemblies (GCA/GCF pairs collapsed) | `guide_presence_*.csv` |
| 5 | `05_offtarget_check.py` | Off-target scan on H37Rv (NGG, up to 3 mismatches) | `offtargets.csv` |
|   | *(external)* | Score guides with **CRISPOR**; type scores into `data/crispor_scores.csv` | |
| 6 | `06_final_guide_table.py` | Merges presence + off-targets + CRISPOR scores into the final guide table | `final_guide_table.csv` |
| 7 | `07_rpoB_conservation_plot.py` | Per-position rpoB conservation plot (figure) | `rpoB_conservation_plot.png` |
| 8 | `08_cross_lineage_core_genes.py` | Core genes per lineage and named core genes shared by all lineages | `cross_lineage_*.csv` |

## Example commands

```bash
cd scripts
python 01_core_gene_summary.py ../data/L1_gene_presence_absence.csv --output ../results/core_gene_summary_L1.csv --dedupe
python 02_conserved_regions.py ../data/rpoB_alignment.fasta --output ../results/conserved_rpoB_regions.csv --dedupe
python 03_cas9_candidate_scan.py ../data/H37Rv_rpoB.fasta --conserved ../results/conserved_rpoB_regions.csv --output ../results/cas9_candidates.csv
python 04_guide_presence.py --guides ../data/guides.tsv --root /path/to/tb_project --out ../results/guide_presence
python 05_offtarget_check.py --guides ../data/guides.tsv --genome /path/to/H37Rv.fna --out ../results/offtargets.csv
python 06_final_guide_table.py --guides ../data/guides.tsv --presence ../results/guide_presence_summary.csv \
    --offtargets ../results/offtargets.csv --crispor ../data/crispor_scores.csv --out ../results/final_guide_table.csv
python 07_rpoB_conservation_plot.py --aln ../data/rpoB_alignment.fasta --dedupe --out ../results/rpoB_conservation_plot.png
python 08_cross_lineage_core_genes.py --input L1=../results/core_gene_summary_L1.csv --input L2=../results/core_gene_summary_L2.csv --out ../results/cross_lineage
```

## Environment

Python 3 with `numpy` and `matplotlib` (`pip install -r requirements.txt`).
External tools: Panaroo, FastTree, MAFFT, CRISPOR.

## Limitations

- Some assemblies exist as both GCA_ and GCF_ copies (1,116 genome files = 599 unique assemblies). The pangenome was **not** re-run after removing them; scripts 01, 02, 04 and 07 offer/perform duplicate collapsing so reported numbers are per unique assembly.
- Folders `lineage8` and `lineage9` were empty and are not part of the analysis.
- Panaroo assigns unnamed `group_` IDs separately in each lineage run, so the cross-lineage comparison uses **named** core genes only.
- Off-target search uses NGG PAM only (no NAG), up to 3 mismatches, on H37Rv; CRISPOR was used as an independent check.
