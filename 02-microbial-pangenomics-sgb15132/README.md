# Pangenomics of SGB15132 (*Flavonifractor plautii*) MAGs

*Course: Computational Microbial Genomics — MSc QCB, University of Trento (A.Y. 2020/21).*
*Group project: Leonardo Golinelli, Irene Moratti, Federica Rignanese.*

## Question
Characterise 31 high-quality metagenome-assembled genomes (MAGs) from human gut metagenomes assigned to one species-level genome bin, plus 2 GenBank reference genomes: annotation, pangenome structure, taxonomy and phylogeny in relation to host metadata.

## Workflow
1. **QC** of MAGs (completeness > 90 %, redundancy < 5 %, strain heterogeneity < 0.5) — Python plots.
2. **Annotation** — Prokka on each genome.
3. **Pangenome** — Roary (`-i 95 -cd 90`), with and without reference genomes; plots with `roary_plots.py` and `create_pan_genome_plots.R`.
4. **Phylogeny** — accessory-gene presence/absence tree (Roary) and core-gene alignment tree (`roary -e -n` → FastTree GTR), visualised with host metadata in iTOL.
5. **Taxonomic assignment** — PhyloPhlAn 3 (`phylophlan_metagenomic`) against the SGB database.

All tools were run from a dedicated **conda** environment on Linux. Commands: [`pipeline/annotation_pangenome.sh`](pipeline/annotation_pangenome.sh) (**reconstructed** from the lab notes).

## Key results
- Taxonomy: `s__Flavonifractor_plautii | t__SGB15132` (known SGB), average Mash distance ≈ 0.03 (< 0.05 threshold).
- **Open pangenome**. Roary summary (`results/`):

| Run | Core | Shell | Cloud | Total |
|---|---|---|---|---|
| 31 MAGs | 2,178 | 1,904 | 2,181 | 6,263 |
| 31 MAGs + GCA_000239295 | 2,160 | 1,963 | 2,302 | 6,425 |
| 31 MAGs + 2 references | 2,147 | 2,165 | 7,354 | 11,666 |

- Including the references greatly enlarges the cloud genome: one reference is phylogenetically distant (different family), visible in the presence/absence matrix.

| Presence/absence matrix (31 MAGs) | Pangenome composition |
|---|---|
| ![](figures/31_MAGs/pangenome_matrix.png) | ![](figures/31_MAGs/pangenome_pie.png) |

## Contents
```
pipeline/annotation_pangenome.sh   reconstructed commands (Prokka, Roary, FastTree, PhyloPhlAn)
data/                              SGB15132 sample metadata and bin QC table
results/roary_*/                   summary statistics + accessory-gene Newick tree per run
figures/  report/report.pdf
```
Genome FASTA files were provided by the course (curatedMetagenomicData MAGs) and are not included.
