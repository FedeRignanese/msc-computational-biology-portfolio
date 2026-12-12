#!/usr/bin/env bash
# =============================================================================
# MAG annotation & pangenome analysis — Computational Microbial Genomics (UniTN, 2021)
# RECONSTRUCTED from the course lab notes and the output folders of the project.
# Environment: conda env with prokka, roary, fasttree, phylophlan (`conda activate cmg`).
# =============================================================================
set -euo pipefail
THREADS=${THREADS:-4}
mkdir -p GFF

# 1. Annotation of each MAG / reference genome
for G in *.fa *.fna; do
  NAME=${G%.*}
  prokka --kingdom Bacteria --cpus $THREADS --outdir $NAME --prefix $NAME $G
  cp $NAME/$NAME.gff GFF/
done

# 2. Pangenome (95 % identity, core = present in >= 90 % of genomes)
roary -p $THREADS -f roary_out -i 95 -cd 90 GFF/*.gff
#    (run again with/without the reference genomes GCA_000239295, GCA_000242155)

# 3. Plots
create_pan_genome_plots.R            # conserved_vs_total / unique_vs_new genes
python roary_plots.py roary_out/accessory_binary_genes.fa.newick roary_out/gene_presence_absence.csv

# 4. Core-gene alignment tree
roary -p $THREADS -f roary_core -e -n -i 95 -cd 90 GFF/*.gff
FastTree -nt -gtr < roary_core/core_gene_alignment.aln > core_gene.tre   # visualised in iTOL

# 5. SGB taxonomic assignment (full SGB database run, ~8 h)
phylophlan_metagenomic -i bins/ -o SGB15132_phylophlan --nproc $THREADS -n 1 -d SGB.Jul20 --verbose   # SGB database release used by the course
