# MSc Computational Biology — Project Portfolio

Course projects from the **MSc in Quantitative and Computational Biology, University of Trento (2020–2023)**.
Each folder is self-contained: a README (question, data, methods, key results), the analysis code, small result tables, and figures.
Raw sequencing data and large intermediate files are **not** included (see each README for public sources).

| # | Project | Domain | Main tools | Language |
|---|---------|--------|-----------|----------|
| 01 | [Somatic & germline analysis of a tumour–normal WES pair](01-cancer-wes-somatic-analysis/) | Cancer genomics | SAMtools, GATK3 (IndelRealigner, BQSR, UnifiedGenotyper, ASEReadCounter), BCFtools, BEDTools, VarScan2, DNAcopy, CLONETv2, TPES, EthSEQ, SPIA | Bash, R |
| 02 | [Pangenomics of SGB15132 (*Flavonifractor plautii*) MAGs](02-microbial-pangenomics-sgb15132/) | Metagenomics | Prokka, Roary, FastTree, PhyloPhlAn 3, iTOL, conda | Bash, Python |
| 03 | [Huntington's disease RNA-seq: ML classification & network enrichment](03-huntington-rnaseq-ml-networks/) | Transcriptomics / ML | recount2, DESeq2, GeTMM, caret (RF, LDA, Lasso), rScudo, g:Profiler, EnrichNet | R |
| 04 | [TCGA lung cancer: DE, enrichment, TF motifs, PPI network](04-tcga-lung-differential-expression/) | Transcriptomics | edgeR, biomaRt, clusterProfiler, pathview, PWMEnrich, MotifDb, STRING, igraph | R Markdown |
| 05 | [snRNA-seq of prefrontal cortex in major depressive disorder](05-snrnaseq-depression-prefrontal-cortex/) | Single-cell | Seurat (SCTransform, integration), clustifyr, enrichR | R |
| 06 | [Unsupervised domain adaptation with DRCN](06-unsupervised-domain-adaptation-drcn/) | Deep learning | PyTorch, torchvision (AlexNet), TensorBoard, GPU (Colab) | Python |

## Skills demonstrated
- **NGS processing on Linux**: BAM sorting/indexing, indel realignment, base-quality recalibration, germline/somatic variant calling, copy-number segmentation, tumour purity/ploidy estimation.
- **Microbial genomics**: MAG quality control, genome annotation, pangenome analysis, phylogenetics, SGB taxonomic assignment.
- **Transcriptomics**: count normalisation, differential expression, functional/network enrichment, TF-binding-site analysis, PPI networks.
- **Single-cell**: QC, normalisation, batch integration, clustering, reference-based annotation, conserved/condition-specific markers.
- **Machine / deep learning**: supervised classifiers with repeated cross-validation, unsupervised clustering, CNN-based domain adaptation in PyTorch.

## Repository conventions
- `R/`, `pipeline/`, notebooks: analysis code. Hard-coded `setwd()`/absolute paths from the original coursework have been replaced by relative paths; the code is otherwise unchanged.
- `results/`: small output tables. `figures/`: key plots. `report/`: the submitted report.
- Files marked **reconstructed** were rebuilt from the report, course notes and output file names because the original command history was not kept.

## Related work
MSc thesis (PET/CT radiomics & survival modelling in NSCLC) and PhD work (multimodal pathology–transcriptomics models, Slurm/containerised GPU pipelines) are kept in separate repositories.
