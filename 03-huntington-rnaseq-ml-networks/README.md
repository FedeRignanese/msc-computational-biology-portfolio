# Huntington's disease RNA-seq: ML classification & network enrichment

*Course: Network-based Data Analysis — MSc QCB, University of Trento (A.Y. 2021/22). Individual project.*

## Question
Can post-mortem prefrontal-cortex (BA9) expression profiles discriminate Huntington's disease (HD) from controls, and which pathways/networks are dysregulated?

## Data
recount2 study **SRP051844** (GEO GSE64810): 20 HD + 49 control samples, 58,037 genes. Downloaded in the script with the `recount` package.

## Methods (`R/huntington_rnaseq_analysis.R`)
- Filtering (genes with ≥ 50 % zeros in both groups removed) and normalisation (DESeq2 median-of-ratios vs **GeTMM**); feature selection to 5,920 genes.
- PCA, k-means and hierarchical clustering.
- 75/25 train–test split; **Random Forest, LDA, Lasso** with `caret` (5-fold CV repeated 10×) and the rank-based **rScudo** classifier; ROC/AUC with `pROC`.
- Top-200 RF-important genes → over-representation (g:Profiler, DAVID) and network-based enrichment (EnrichNet).

## Key results (test set)
| Model | Accuracy | Sensitivity | Specificity |
|---|---|---|---|
| Random Forest | 0.941 | 0.800 | 1.000 (AUC 0.962) |
| Lasso | 0.824 | 0.800 | 0.833 |
| LDA | 0.765 | 0.800 | 0.750 |

## Contents
```
R/huntington_rnaseq_analysis.R   full analysis (data retrieval -> ML -> enrichment)
results/                          RF-selected features, g:Profiler tables
report/report.pdf
```
