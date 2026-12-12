# Single-nucleus RNA-seq of the prefrontal cortex in major depressive disorder

*Course: Single Cell and Spatial Omics — MSc QCB, University of Trento (A.Y. 2021/22). Individual project.*

Re-analysis of Nagy *et al.*, *Nat Neurosci* 2020 (GEO **GSE144136**, 10x Chromium, ~80k nuclei from 34 donors). For computational reasons, 2 controls and 2 MDD cases were analysed (10,151 nuclei × 30,062 genes).

## Workflow (`R/snrnaseq_mdd_seurat.R`, Seurat)
1. QC (nFeature > 600 → 7,764 nuclei), cell-cycle scoring.
2. **SCTransform** per sample, integration across conditions (4,000 anchor features).
3. PCA (30 PCs), graph-based clustering (resolution 1.2 → 27 clusters), UMAP.
4. Reference-marker annotation with **clustifyr** (excitatory/inhibitory neurons, astrocytes, oligodendrocytes, OPCs).
5. Conserved cluster markers and condition-specific DE per cell type; enrichment with **enrichR** (PanglaoDB, DisGeNET).

## Key findings
- Batch effects removed by integration; microglia and endothelial cells not recovered in the 4-donor subset.
- DE genes in every cluster; oligodendrocytes, OPCs and astrocytes enriched for psychiatric-disorder associations (DisGeNET).

Figures: `figures/` · slides: `slides/presentation.pptx` · markers: `data/marker_genes.tsv`
