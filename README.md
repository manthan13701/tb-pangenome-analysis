# TB Pan-Genome Analysis and CRISPR-Cas9 Guide RNA Design

Computational pan-genome analysis of *Mycobacterium tuberculosis* complex (MTBC) genomes, followed by CRISPR-Cas9 guide RNA design for the conserved drug-target gene **rpoB**.

This is the code and workflow behind our B.Sc. (Hons) Bioinformatics dissertation at the Institute of Biosciences & Technology (IBT), MGM University, Chh. Sambhajinagar (2026-27).

## What is this project about?

TB is still the world's leading cause of death from a single infectious agent, and drug-resistant TB is a growing problem. MTBC has several lineages, so a CRISPR guide designed on one reference strain (like H37Rv) may fail on others. This project looks for a target that stays the same across lineages:

1. Build a pan-genome for each lineage and find the core genes.
2. Pick a conserved, clinically important core gene (**rpoB**, the rifampicin target).
3. Align it across all genomes to find invariant stretches.
4. Design SpCas9 guide RNAs in those stretches and screen them for off-targets and cross-lineage matches.

## Dataset

- 1,123 public MTBC genome assemblies downloaded from NCBI, 1,116 passed QC
- 599 unique assemblies after removing duplicate GenBank/RefSeq records
- Lineages 1-7 plus *M. bovis* (animal-associated)
- Lineages 8 and 9 were not included because no genomes were available

| Group | Genome files | Unique assemblies |
|---|---|---|
| Lineage 1 | 143 | 87 |
| Lineage 2 | 250 | 131 |
| Lineage 3 | 86 | 49 |
| Lineage 4 | 512 | 266 |
| Lineage 5 | 16 | 8 |
| Lineage 6 | 14 | 8 |
| Lineage 7 | 4 | 2 |
| *M. bovis* | 91 | 48 |
| **Total** | **1,116** | **599** |

## Workflow and tools

| Step | Tool | Purpose |
|---|---|---|
| 1 | NCBI Datasets | Download genome assemblies |
| 2 | SeqKit | Genome size and GC content QC |
| 3 | Prokka | Gene prediction and annotation |
| 4 | TB-Profiler | Lineage classification |
| 5 | Panaroo | Pan-genome per lineage |
| 6 | FastTree, iTOL | Phylogenetic trees and visualization |
| 7 | `01_core_gene_summary.py`, `08_cross_lineage_core_genes.py` | Core genes per lineage; compare across lineages |
| 8 | MAFFT | rpoB alignment |
| 9 | `02_conserved_regions.py`, `03_cas9_candidate_scan.py` | Conserved windows; candidate guide sites |
| 10 | `05_offtarget_check.py` | Off-target analysis on H37Rv |
| 11 | `04_guide_presence.py` | Exact-match search of guides in all assemblies |
| 12 | CRISPOR 5.2 | Specificity and efficiency scores |
| 13 | `06_final_guide_table.py` | Merge presence, off-target and CRISPOR scores into the final guide table |
| 14 | `07_rpoB_conservation_plot.py` | rpoB conservation figure |

Pan-genome gene classes (per lineage): **core** (99-100% of genomes), **soft-core** (95-<99%), **shell** (15-<95%), **cloud** (<15%).

## Repository structure

> Adjust this to match your actual folders.

```
tb-pangenome-analysis/
├── data/              # accession lists, lineage sorting tables
├── scripts/           # custom Python scripts
├── results/
│   ├── pangenome/     # Panaroo outputs per lineage
│   ├── trees/         # FastTree Newick files
│   ├── rpoB/          # alignment and conservation results
│   └── guides/        # candidate gRNAs, CRISPOR outputs
├── README.md
└── LICENSE
```

## Installation

Most tools can be installed with conda:

```bash
conda create -n tbpan -c conda-forge -c bioconda \
  ncbi-datasets-cli seqkit prokka tb-profiler panaroo fasttree mafft python=3.10
conda activate tbpan
pip install numpy matplotlib
```

CRISPOR 5.2 is used separately: https://github.com/maximilianh/crisporWebsite

## How to run

**1. Download genomes**
```bash
datasets download genome accession --inputfile accessions.txt --include genome
```

**2. Quality control (genome size and GC content)**
```bash
seqkit stats -a genomes/*.fna > qc_stats.tsv
```

**3. Annotation**
```bash
prokka --outdir prokka/SAMPLE --prefix SAMPLE genomes/SAMPLE.fna
```

**4. Lineage classification**
```bash
tb-profiler profile --fasta genomes/SAMPLE.fna --prefix SAMPLE
```

**5. Pan-genome per lineage**
```bash
panaroo -i lineage1/*.gff -o panaroo_L1 -t 8
```

**6. Phylogenetic tree (view in iTOL)**
```bash
FastTree -nt -gtr core_gene_alignment.aln > lineage1.nwk
```

**7. rpoB alignment**
```bash
mafft --auto rpoB_all.fasta > rpoB_aligned.fasta
```

**8. Guide design, off-target and presence check**
```bash
python scripts/**8. Core genes, conserved regions, guide design and checks**  Run these from the `scripts/` folder, in this order:  ```bash cd scripts  # core genes for each lineage (repeat for L2 to L7) python 01_core_gene_summary.py /path/to/panaroo_L1/gene_presence_absence.csv \     --output ../results/pangenome/core_gene_summary_L1.csv  # conserved windows in the rpoB alignment python 02_conserved_regions.py /path/to/rpoB_aligned.fasta \     --output ../results/rpoB/conserved_rpoB_regions.csv --dedupe  # candidate SpCas9 guides on H37Rv rpoB python 03_cas9_candidate_scan.py /path/to/H37Rv_rpoB.fasta \     --conserved ../results/rpoB/conserved_rpoB_regions.csv \     --output ../results/guides/cas9_candidates.csv  # guide presence in all genomes (unique assemblies) python 04_guide_presence.py --guides ../data/guides.tsv \     --root /path/to/genomes --out ../results/guides/guide_presence  # off-target check on H37Rv python 05_offtarget_check.py --guides ../data/guides.tsv \     --genome /path/to/H37Rv.fna --out ../results/guides/offtargets.csv ```  Then score the guides with CRISPOR 5.2 against H37Rv (NC_000962.3) and save the scores in `data/crispor_scores.csv`.  ```bash # final guide table python 06_final_guide_table.py --guides ../data/guides.tsv \     --presence ../results/guides/guide_presence_summary.csv \     --offtargets ../results/guides/offtargets.csv \     --crispor ../data/crispor_scores.csv \     --out ../results/guides/final_guide_table.csv  # conservation figure python 07_rpoB_conservation_plot.py --aln /path/to/rpoB_aligned.fasta \     --dedupe --out ../results/rpoB/rpoB_conservation_plot.png  # core genes shared across lineages (add one --input per lineage, L1 to L7) python 08_cross_lineage_core_genes.py \     --input L1=../results/pangenome/core_gene_summary_L1.csv \     --input L2=../results/pangenome/core_gene_summary_L2.csv \     --out ../results/pangenome/cross_lineage ```.py
```
Then score the guides with CRISPOR 5.2 against H37Rv (NC_000962.3).

## Guide RNA summary

| Guide | Role | Matches in 599 unique assemblies |
|---|---|---|
| G5 | Leading | 599 |
| G2 | Leading | 598 |
| G3 | Leading | 599 |
| G1 | Backup | 599 |
| B1 | Backup | 599 |
| B2 | Removed from shortlist | |

> Add the actual 20-nt sequences here if you're okay making them public.

## Citation

If you use this work, please cite:

> Gaikwad, M. B., & Bhosale, A. C. (2026). *Computational Pan-Genome Analysis and CRISPR-Cas9 Guide RNA Design for Conserved Drug Target Genes in Mycobacterium tuberculosis*. B.Sc. (Hons) Bioinformatics dissertation, Institute of Biosciences & Technology, MGM University, Chh. Sambhajinagar.

## License

This project is licensed under the MIT License. See the `LICENSE` file.

## Key results

**Pan-genome**
- Pan-genome size ranged from 4,043 genes (Lineage 7) to 4,936 genes (Lineage 4).
- 1,016 named core genes were shared across all seven human-associated lineages, including rpoB and katG. This is a minimum count, since unnamed genes (about 54-60% of core genes) could not be matched across lineages.

**rpoB conservation**
- 1,012 sequences aligned, from 543 unique assemblies.
- 3,388 of 3,519 gene positions (96.3%) were identical in all sequences.
- 38 identical stretches of at least 23 bp were found.
- Positions 1,250-1,400 were excluded from guide design because this region is linked to rifampicin resistance.

**Guide RNAs**
- 6 SpCas9 guides were shortlisted (G1, G2, G3, G5, B1, B2).
- All 6 had exactly one perfect match in H37Rv (NC_000962.3), with no off-target matches with 1 or 2 mismatches.
- 5 of 6 matched all 599 unique assemblies (G2 matched 598).
- Leading candidates: **G5, G2, G3**. Backups: **G1, B1**.

## Limitations

- The study is fully computational, with no lab validation.
- Lineages are unevenly represented (Lineages 5-7 have very few genomes), so their core genes are hard to compare with larger lineages.
- Duplicate genome records were kept in the pan-genome analysis, and it was not repeated on a non-redundant dataset. This may affect gene frequencies.
- Off-target sites were checked only against H37Rv.
- CRISPOR scoring models were built mostly on eukaryotic data, so scores are rough estimates for *M. tuberculosis*.
- Results describe this dataset only and do not guarantee the same sequence in future isolates.

## Future work

- Add Lineages 8 and 9
- Get more genomes for underrepresented lineages
- Repeat the pan-genome analysis with a non-redundant dataset
- Look at other conserved core genes
- Experimental validation in authorized labs under proper biosafety guidelines

## Authors

- Manthan Gaikwad
- Ankita Bhosale

**Guide:** Ms. Arpita Kharat, Research Assistant, IBT, MGM University

## Disclaimer

This work is for research and educational purposes. The findings are preliminary computational results and not proof of therapeutic efficacy.

## Key references

- Tonkin-Hill et al. (2020). Panaroo. *Genome Biology*, 21, 180.
- Dar et al. (2020). Pangenome analysis of *M. tuberculosis*. *Antibiotics*, 9(11), 819.
- Gagneux & Small (2007). Global phylogeography of *M. tuberculosis*. *Lancet Infect Dis*, 7(5), 328-337.
- Ngabonziza et al. (2020). Lineage 8. *Nature Communications*, 11, 2917.
- Coscolla et al. (2021). Lineage 9. *Microbial Genomics*, 7(2).
- WHO (2025). Global tuberculosis report 2025.
