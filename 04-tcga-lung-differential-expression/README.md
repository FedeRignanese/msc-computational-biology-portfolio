# TCGA lung cancer: differential expression, enrichment, TF motifs and PPI network

*Course: Bioinformatics Resources — MSc QCB, University of Trento (A.Y. 2021/22). Individual project.*

## Data
TCGA lung-cancer RNA-seq counts, 50 tumour vs 50 normal samples (subset provided by the course as `.RData`; not redistributed).

## Workflow (`tcga_lung_analysis.Rmd`, rendered: `tcga_lung_analysis.html`)
1. Protein-coding gene selection with **biomaRt**; count filtering; TMM normalisation.
2. Differential expression with **edgeR** GLM (p < 0.01, |logFC| > 1.5, logCPM > 1); volcano plot and annotated heatmap.
3. GO (BP, MF) and KEGG enrichment with **clusterProfiler**; KEGG visualisation with **pathview** (cell cycle, hsa04110).
4. TF-binding-site enrichment in promoters (500 bp upstream) with **PWMEnrich** + **MotifDb**; empirical PWM score thresholds (99.75 %) and pattern matching.
5. PPI network of DE genes from **STRING**, analysed in **igraph** (largest connected component, centrality).

## Key results
- 1,252 up-regulated and 893 down-regulated protein-coding genes (unique Ensembl IDs; `results/`).
- Largest connected components: 1,187 nodes (up-regulated network), 801 nodes (down-regulated network).

![](figures/hsa04110.pathview.png)
