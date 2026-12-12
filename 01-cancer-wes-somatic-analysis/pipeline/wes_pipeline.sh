#!/usr/bin/env bash
# =============================================================================
# Tumour-normal WES pipeline — Computational Human Genomics project (UniTN, 2021)
#
# RECONSTRUCTED: the original command history was not saved. This script was
# rebuilt from the project report, course lab notes and the names of the output
# files produced at the time. Tool versions: GATK 3.x (-T syntax), VarScan v2.3.9.
# Run on a Linux workstation; R steps are in ../R/.
# =============================================================================
set -euo pipefail

REF=human_g1k_v37.fasta
CAPTURE=Captured_Regions.bed
GATK="java -jar GenomeAnalysisTK.jar"
VARSCAN="java -jar VarScan.v2.3.9.jar"

# --- 1. Sort, index, mapping statistics --------------------------------------
for S in Control Tumor; do
  samtools sort ${S}.bam -o ${S}.sorted.bam
  samtools index ${S}.sorted.bam
  samtools flagstat ${S}.sorted.bam > ${S}.flagstat.txt
done

# --- 2. Indel realignment + base quality score recalibration -----------------
for S in Control Tumor; do
  $GATK -T RealignerTargetCreator -R $REF -I ${S}.sorted.bam \
        -known gold.standard.indels.vcf -L $CAPTURE -o ${S}_realigned.intervals
  $GATK -T IndelRealigner -R $REF -I ${S}.sorted.bam \
        -targetIntervals ${S}_realigned.intervals -known gold.standard.indels.vcf \
        -o ${S}.realigned.bam
  $GATK -T BaseRecalibrator -R $REF -I ${S}.realigned.bam -L $CAPTURE \
        -knownSites hapmap_3.3.b37.vcf -knownSites gold.standard.indels.vcf \
        -o ${S}.Recal.table
  $GATK -T PrintReads -R $REF -I ${S}.realigned.bam -BQSR ${S}.Recal.table \
        -o ${S}.recalibrated.bam
  $GATK -T BaseRecalibrator -R $REF -I ${S}.realigned.bam -L $CAPTURE \
        -knownSites hapmap_3.3.b37.vcf -knownSites gold.standard.indels.vcf \
        -BQSR ${S}.Recal.table -o ${S}.After.Recal.table
  $GATK -T AnalyzeCovariates -R $REF -before ${S}.Recal.table \
        -after ${S}.After.Recal.table -plots recal_plot_${S}.pdf
done

# --- 3. Germline variants on the normal sample -------------------------------
$GATK -T UnifiedGenotyper -R $REF -I Control.recalibrated.bam -L $CAPTURE -o Control.vcf
bcftools view -i 'GT="het"' Control.vcf > Control.het.vcf          # heterozygous SNPs
bgzip -f Control.het.vcf && tabix -p vcf Control.het.vcf.gz
bcftools isec -p pathogenic_SNPs Control.het.vcf.gz clinvar_20210517_Pathogenic.vcf.gz
# -> pathogenic_SNPs/0002.vcf : heterozygous SNPs that are ClinVar-pathogenic

# --- 4. Ancestry: Rscript ../R/EthSEQAncestry.R  (input: BAMs_List.txt) -------

# --- 5. Somatic copy number ---------------------------------------------------
for S in Control Tumor; do
  samtools mpileup -q 1 -f $REF -l $CAPTURE ${S}.recalibrated.bam > ${S}.recal.pileup
done
$VARSCAN copynumber Control.recal.pileup Tumor.recal.pileup SCNA
$VARSCAN copyCaller SCNA.copynumber --output-file SCNA.copynumber.called
# CBS segmentation + heterozygous-deletion selection: Rscript ../R/SCNA.R
#   -> SCNA.copynumber.called.seg, hemi.deletions.bed (-0.85 < log2R < -0.25)

# --- 6. Somatic SNVs ------------------------------------------------------------
$VARSCAN somatic Control.recal.pileup Tumor.recal.pileup somatic
$VARSCAN processSomatic somatic.snp     # -> somatic.snp.{Somatic,Germline,LOH}[.hc]
awk 'NR>1 {print $1"\t"$2-1"\t"$2}' somatic.snp.Somatic.hc > SNVs.bed

# --- 7. Impact on DNA-repair genes -----------------------------------------------
bedtools intersect -a RepairGenes.bed -b hemi.deletions.bed -wa -wb > task_8.result
bedtools intersect -a hemi.deletions.bed -b <(grep -v '^#' pathogenic_SNPs/0002.vcf \
        | awk '{print $1"\t"$2-1"\t"$2}') -wa -wb > task7.result
bedtools intersect -a RepairGenes.bed -b SNVs.bed -u > repair_genes_with_SNVs.bed

# --- 8. Allele counts at heterozygous SNPs (input for CLONET / TPES) -------------
for S in Control Tumor; do
  $GATK -T ASEReadCounter -R $REF -I ${S}.recalibrated.bam \
        -sites Control.het.vcf.gz -U ALLOW_N_CIGAR_READS -o ${S}.csv
done
# Purity/ploidy:  Rscript ../R/CLONET_TPES.R
# Sample identity: Rscript ../R/SPIA.R
