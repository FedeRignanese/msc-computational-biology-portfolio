# Somatic & germline analysis of a tumour–normal WES pair

*Course: Computational Human Genomics — MSc QCB, University of Trento (A.Y. 2020/21). Individual project.*

## Question
Given matched tumour and normal whole-exome BAMs (TCGA case TCGA-A7-A4SE, captured regions only), characterise the germline background, the somatic copy-number landscape and somatic SNVs, and assess their impact on DNA-repair genes.

## Workflow
1. **Pre-processing** — `samtools sort/index/flagstat`; GATK3 `RealignerTargetCreator` + `IndelRealigner` (1000G gold-standard indels); BQSR with `BaseRecalibrator` → `PrintReads` → second pass + `AnalyzeCovariates`.
2. **Germline variants** — GATK `UnifiedGenotyper` on captured regions → `bcftools filter` for heterozygous SNPs → `bcftools isec` against ClinVar pathogenic variants.
3. **Ancestry** — EthSEQ on the normal BAM (`R/EthSEQAncestry.R`).
4. **Somatic copy number** — `samtools mpileup` → VarScan2 `copynumber` + `copyCaller` (GC-adjusted log2R) → CBS segmentation with DNAcopy (`R/SCNA.R`) → heterozygous-deletion segments (−0.85 < log2R < −0.25).
5. **Somatic SNVs** — VarScan2 `somatic` + `processSomatic`.
6. **Impact on DNA-repair genes** — `bedtools intersect` of repair-gene regions with deletions and SNVs.
7. **Purity / ploidy / clonality** — GATK `ASEReadCounter` on informative SNPs → CLONETv2 and TPES (`R/CLONET_TPES.R`).
8. **Sample identity** — SPIA genotype distance between normal and tumour (`R/SPIA.R`).

The shell steps are in [`pipeline/wes_pipeline.sh`](pipeline/wes_pipeline.sh) (**reconstructed**, see header).

## Key results (from the report)
- 1 heterozygous **pathogenic germline SNP in *BRCA1*** (chr17:41246494, C>A; ClinVar: familial breast–ovarian cancer 1), lying inside a **hemizygous deletion** (chr17:38.93–47.13 Mb, mean log2R −0.64) → loss of the wild-type allele.
- 43 segments compatible with heterozygous deletions; 533 somatic SNVs.
- CLONET: **ploidy 2.41, DNA admixture 0.36**; most segments are clonal hemizygous deletions, one copy-neutral LOH.
- EthSEQ: African ancestry. SPIA: normal and tumour genotypes "Similar" (distance 0.074) → same individual.

| CBS segmentation | CLONET β vs log2R |
|---|---|
| ![](figures/cbs_segmentation.png) | ![](figures/clonet_beta_vs_logr.png) |

BQSR before/after (tumour): ![](figures/bqsr_tumor.png)

## Contents
```
pipeline/wes_pipeline.sh   reconstructed shell pipeline (SAMtools, GATK3, BCFtools, VarScan2, BEDTools)
R/                         SCNA.R, CLONET_TPES.R, SPIA.R, EthSEQAncestry.R
results/                   repair genes in deletions, BRCA1 SNP/deletion overlap, SPIA, EthSEQ report
figures/  report/report.pdf
```

## Data
BAMs, reference (human_g1k_v37), ClinVar and HapMap/1000G resources were provided by the course and are **not redistributed** (TCGA data are controlled-access).
