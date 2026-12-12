rm(list=ls());verbose<-TRUE; options(max.print=1000);getOption("max.print")

library(SPIAssay)

## set param for high MAF SNPs
spia_parameters <- list(Pmm = 0.1, nsigma = 2, Pmm_nonM = 0.6, nsigma_nonM = 3, PercValidCall=0.7)

control <- read.table("Control.SPIA.csv", header=T, sep="\t")
control$AF <- control$refCount/control$totalCount

control$genotype <- ifelse(control$AF >= 0.8, '2',
                           ifelse(control$AF <= 0.2, '0', '1'))
                           

tumor <- read.table("Tumor.SPIA.csv", header=T, sep="\t")
tumor$AF <- tumor$refCount/tumor$totalCount

tumor$genotype <- ifelse(tumor$AF >= 0.8, '2',
                           ifelse(tumor$AF <= 0.2, '0', '1'))
##genotype data
control_genotypes <- control[,c(3,15)]
tumor_genotypes <- tumor[,c(3,15)]                           


commonSNPs <- merge(control_genotypes, tumor_genotypes, by = "variantID" )
colnames(commonSNPs) <- c("SNP_ID", "control", "tumor") ; dim(commonSNPs)

## run test
SPIA_selected <-  SPIATest(x = commonSNPs, row.names = T, test.param = spia_parameters) 
## visualize distances
SPIAPlot(SPIA_selected)
## check output matrix
head(SPIA_selected["SPIAresult"]);
##look at distances histogram
hist(as.numeric(SPIA_selected$SPIAresult[,3]),breaks = 100,xlim=c(0,1))
## save output matrix
write.table(SPIA_selected["SPIAresult"],paste("output_","selected",".txt",sep=""),sep="\t",quote=FALSE,row.names=FALSE)
