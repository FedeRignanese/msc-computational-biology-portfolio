library("caret")
library("GEOquery")
library("useful")
library("Biobase")
library("tidyverse")
library("mgsub")
library("pca3d")
library("pROC")
library("glmnet")
library("rScudo")
library("igraph")
library("RColorBrewer")


##########################
#Federica Rignanese

#Biological Networks & Data Analysis
#a.a. 2021/2022
#########################


#----------------------------------------DATA RETRIEVAL--------------------------------------------

################# RECOUNT2 ####################

library("recount")

## Download the RangedSummarizedExperiment object at the 
#gene level for study SRP051844
download_study('SRP051844', type='rse-gene')
## Load the data
load(file.path('SRP051844', 'rse_gene.Rdata'))

#COUNTS
coverage_counts <- as.data.frame(assay(rse_gene))
## Scale counts: from coverage counts to read counts
rse <- scale_counts(rse_gene)
dim(rse)
countsDF <- as.data.frame(rse@assays@data$counts) 

#GENES' (FEATURE) INFORMATION
gene_info <- as.data.frame(rowRanges(rse_gene))

#METADATA
colDataDF<-as.data.frame(rse@colData)
View(colDataDF)
#diagnosis
diagnosis <- sapply(colDataDF$characteristics, "[", 2)
diagnosis <- sapply(strsplit(diagnosis, ": "), "[", 2)
diagnosis <- factor(diagnosis)
levels(diagnosis)<-c("HD", "N")
diagnosis <-factor(diagnosis, levels=c("N", "HD"))
colDataDF$diagnosis <- diagnosis



######### Other #############
#Mean vs Variance 
#Control
mean_counts <- apply(countsDF[,1:49], 1, mean)        
variance_counts <- apply(countsDF[,1:49], 1, var)
df <- data.frame(mean_counts, variance_counts)

ggplot(df) +
  geom_point(aes(x=mean_counts, y=variance_counts)) + 
  scale_y_log10(limits = c(1,1e9)) +
  scale_x_log10(limits = c(1,1e9)) +
  geom_abline(intercept = 0, slope = 1, color="red")
#HD
mean_countsHD <- apply(countsDF[,50:69], 1, mean) 
variance_countsHD <- apply(countsDF[,50:69], 1, var)
dfHD <- data.frame(mean_counts, variance_counts)

ggplot(dfHD) +
  geom_point(aes(x=mean_countsHD, y=variance_countsHD)) + 
  scale_y_log10(limits = c(1,1e9)) +
  scale_x_log10(limits = c(1,1e9)) +
  geom_abline(intercept = 0, slope = 1, color="red")
#Mean != variance <-- divergence from diagonal
######Variance>mean --> No posisson, but negative binomial distribution
#Gene with higher mean expression have higher variance <-- above diagonal
#??Heteroscedasticity for less expressed genes (variability in the variance) <-- scattering 
#in the lowest part (! not really present here thanks to a lot of replicates)

#Distribution of counts in one sample
ggplot() +
  geom_histogram(aes(countsDF$SRR1747147), stat = "bin", bins = 200) +
  xlab("Raw expression counts") +
  ylab("Number of genes")







#----------------------------------------PRE-PROCESSING-----------------------------------------------------

#LOW EXPRESSED GENE FILTERING

### Check  that all rows labels in metadata are columns in data
all(colnames(countsDF) == rownames(colDataDF))

nControl<-sum(colDataDF$diagnosis=="N")
nHD<-sum(colDataDF$diagnosis=="HD")

condition=c()
for(i in 1:nrow(countsDF)) {
  tmp<-all(sum(countsDF[i,1:49]>0)>nControl/2, sum(countsDF[i,50:69]>0)>nHD/2)
  condition<-append(condition,tmp)
} 
#filtered if more than 50% of the HD or C samples had zero counts
filtered<-countsDF[condition,]
dim(filtered) #30736 filtered genes

#------------------NORMALIZATION-----------------------

############## GeTMM ####################

#All the m.l. procedures applied in this analysis leverage
#data normalized with this method

library("edgeR")
 
#(accounts also for gene length for within-sample comparison)
gene_length<-gene_info[rownames(gene_info) %in% rownames(filtered),7]

# calculate RPK for each gene --> raw read counts/length gene (kb).
rpk <- (filtered*(10^3)/gene_length)

# for normalization purposes, no grouping of samples
group <- c(rep("A",69))
rpk.norm <- DGEList(counts=rpk,group=group)
rpk.norm <- calcNormFactors(rpk.norm)

counts_GeTMM <- as.data.frame(cpm(rpk.norm))
boxplot(counts_GeTMM, ylim=c(0,4000))

#### LOG
log_counts_GeTMM <- log2(counts_GeTMM+1)
boxplot(log_counts_GeTMM)

########### DESeq2 Median-of-Ratio ###############

library("DESeq2")

#Create DESeq object
dds <- DESeqDataSetFromMatrix(countData = filtered, 
                              colData = colDataDF, 
                              design = ~ diagnosis)
View(counts(dds))
#Normalization factors for each sample
dds <- estimateSizeFactors(dds)
sizeFactors(dds)
#retrieve the normalized counts matrix
normalized_counts_deseq <- as.data.frame(counts(dds, normalized=TRUE))
boxplot(normalized_counts_deseq)

#### LOG
log_counts_deseq <- log2(normalized_counts_deseq+1)
boxplot(log_counts_deseq)


#-----------------------------------------FEATURE SELECTION--------------------------------------

#1) Checking distributions of gene1 in C and HD samples
gene2C<-log_counts_GeTMM[2,1:49]
gene2HD<-log_counts_GeTMM[2,50:69]

#Control
ggplot() +
  geom_histogram(aes(t(gene2C)), stat = "bin", bins = 200) +
  xlab("Raw expression counts") +
  ylab("Number of samples")
#HD
ggplot() +
  geom_histogram(aes(t(gene2HD)), stat = "bin", bins = 200) +
  xlab("Raw expression counts") +
  ylab("Number of samples")


#------------------- WILCOXON -----------------------------

CTRL <- log_counts_GeTMM[,1:49]
HD<- log_counts_GeTMM[,50:69]

rowWiseWilcoxon <- function(control, disease, pvalue){
  res=c()
  for (i in 1:nrow(control)){
    w<-wilcox.test(as.numeric(control[i,]), as.numeric(disease[i,]))
    if (w$p.value < pvalue) {
      gene<-rownames(control[i,])
      res<-append(res, gene)
    }  }
  return(res)
}

result <- rowWiseWilcoxon(CTRL, HD, 0.01)
WilcLogSelectedGenes <- log_counts_GeTMM[result,]
boxplot(WilcLogSelectedGenes)
#5920 genes (on the paper: 5480)


#------------------------------------------  PCA  --------------------------------------------

pca <- prcomp(t(WilcLogSelectedGenes))
summary(pca)

#Screeplot
plot(pca)

library("FactoMineR")
library("factoextra")
fviz_eig(pca)

rot<-pca$rotation
rownames(which(pca$rotation==max(pca$rotation[,"PC1"]), arr.ind = T))

#Plot
colors<-c("red", "black")
plot(pca$x [,1], pca$x [,2], xlab ="PCA1", ylab ="PCA2", main="PCA for components 1&2", type="p", pch=16, col=colors[as.factor(colDataDF$diagnosis)])
legend("bottomright", legend = c("Huntington", "Control"), pch = 16, col = colors)


#--------------------------------------------CLUSTERING--------------------------------------------


#----------------------K-MEANS-------------------------
k <- 2
set.seed(3)

kmeans_result <- kmeans(t(WilcLogSelectedGenes), k)
table(kmeans_result$cluster)
plot(kmeans_result, data=t(WilcLogSelectedGenes)) + geom_text(aes(label=colDataDF$diagnosis),hjust =0,vjust=0)

#-----------------  HIERARCHICAL  ----------------------

dist_matrix=dist(t(WilcLogSelectedGenes))
hc_result = hclust(dist_matrix , method = "comp")

k<-2
groups <- cutree(hc_result, k=k)
table(groups)
#45 & 24

plot(hc_result, hang <- -1, labels=colDataDF[hc_result$labels,22], xlab="Distance")
rect.hclust(hc_result, k=2, which=NULL, x=NULL, h=NULL, border=2, cluster=NULL) 	#red boxes to show groups


#------------------------------------------  TRAINING/TEST SET  --------------------------------------------
set.seed(67)

diagnosis <- colDataDF$diagnosis
trainIndex <- createDataPartition(diagnosis, p = 0.75, list = FALSE, times = 1)  #Index of samples for training set
length(trainIndex) #52 for training, 17 for testing

training <- WilcLogSelectedGenes[,trainIndex]    
test <- WilcLogSelectedGenes[,-trainIndex]       

training_class <- colDataDF$diagnosis[colDataDF$run %in% colnames(training)]
test_class <- colDataDF$diagnosis[colDataDF$run %in% colnames(test)]


#---------------------------------------RANDOM FOREST--------------------------------------------------------------------------------------------------
set.seed(1)  
#5-fold repeated 10 times 
mycontrol <- trainControl(method='repeatedcv', number=5, repeats=10)
tunegrid <- expand.grid(.mtry=100)

rf_fit <- train(t(training), as.factor(training_class), method = 'rf', metric="Accuracy",
                      tuneGrid = tunegrid , trControl = mycontrol)
rf_fit     

rf_pred <- predict(rf_fit, t(test)) 
confusionMatrix(rf_pred, test_class)  

#ROC
rf_roc <- plot.roc(as.numeric(rf_pred), as.numeric(test_class), print.auc=T)

#GENE IMPORTANCE
rf_imp <- varImp(rf_fit)
rf_imp <- rf_imp$importance
rf_imp_sort <- arrange(rf_imp, desc(Overall))
rf_features<-rownames(rf_imp_sort)[1:200]

t <- is.element(rownames(WilcLogSelectedGenes), rf_features)
rf_features_count <- WilcLogSelectedGenes[t,]

hmcol <-colorRampPalette(brewer.pal(11, "PuOr"))(256)
colnames(rf_features_count) <- diagnosis
csc <- rep(hmcol[50], 69)
csc[diagnosis=="HD"]<-hmcol[200]
heatmap(as.matrix(rf_features_count), scale="row", col=hmcol, ColSideColors = csc)


#---------------------------------------LINEAR DISCRIMINANT ANALYSIS--------------------------------------------------------------------------------------------------

lda_fit <- train(t(training), as.factor(training_class), method = 'lda', 
                   metric = 'Accuracy', trControl = mycontrol)
lda_fit

lda_pred <- predict(lda_fit, t(test))
confusionMatrix(lda_pred, test_class)

#ROC
lda_roc <- plot.roc(as.numeric(lda_pred), as.numeric(test_class), print.auc=T)


#--------------------------------------------LASSO--------------------------------------------------------------------------------------------------

ctrl <- trainControl(method = "cv", classProbs = TRUE, summaryFunction = twoClassSummary)
lasso_fit <- train(t(training), training_class, method = "glmnet", family = "binomial", tuneGrid = expand.grid(alpha = 1, lambda = seq(0,1,by=0.05)),
                  trControl = ctrl, metric = "ROC")
plot(lasso_fit) 
pred <- predict(lasso_fit, t(test), type="prob") 
pred2 <- predict(lasso_fit, t(test), type="raw", s=lasso_fit$finalModel$lambdaOpt)

pred
pred2

confusionMatrix(pred2, test_class)
auc <- roc(test_class, pred[[2]]) 
print(auc$auc)
plot(auc)


#--------------------------------------- RSCUDO --------------------------------------------------------------------------------------------------
set.seed(67)

diagnosis <- colDataDF$diagnosis
trainIndex <- createDataPartition(diagnosis, p = 0.75, list = FALSE, times = 1)  #Index of samples for training set
length(trainIndex) #52 for training, 17 for testing

training_scudo <- log_counts_GeTMM[,trainIndex]    
test_scudo <- log_counts_GeTMM[,-trainIndex]       

training_class_scudo <- colDataDF$diagnosis[colDataDF$run %in% colnames(training_scudo)]
test_class_scudo <- colDataDF$diagnosis[colDataDF$run %in% colnames(test_scudo)]

# analyze training set + Wilcoxon
train_res <- scudoTrain(training_scudo, groups = training_class_scudo, nTop = 100, nBottom = 100, alpha = 0.01)
train_res 

# inspect signatures 
upSignatures(train_res)[1:5,1:5] 
consensusUpSignatures(train_res)[1:5,]

# generate and plot map of training samples 
train_net <- scudoNetwork(train_res, N = 0.35) 
scudoPlot(train_net, vertex.label = NA)

# perform validation using testing samples 
test_res <- scudoTest(train_res, test_scudo, test_class_scudo, nTop = 100, nBottom = 100)
test_net <- scudoNetwork(test_res, N = 0.35) 
scudoPlot(test_net, vertex.label = NA)
# identify clusters on map library("igraph") 
test_clust <- cluster_spinglass(test_net, spins = 2) 
plot(test_clust, test_net, vertex.label = NA)


# perform classification 
class_res <- scudoClassify(training_scudo, test_scudo, N = 0.35, nTop = 100, nBottom = 100, trainGroups = training_class_scudo, alpha = 0.01)
confusionMatrix(class_res$predicted, test_class_scudo)
#accuracy=76

scudo_roc <- plot.roc(as.numeric(class_res$predicted), as.numeric(test_class_scudo), print.auc=T)


#--------------------------------------- ENRICHMENT ANALYSIS --------------------------------------------------------------------------------------------------
#Creating gene symbol .txt file from random forest 200 most important genes
length(rf_features)
rf_features_mod <- sapply(strsplit(rf_features, "\\."), "[", 1)
write.csv(as.matrix(rf_features_mod), "rf_features_mod.txt", row.names = F, quote = F)

#gProfiler identifies a greatest number of official gene symbols
gProfiler<-read.csv("gProfiler.csv", sep=",")
symbols_gProfiler <- gProfiler$name
write.csv(as.matrix(symbols_gProfiler), "symbols_RF_gProfiler.txt", row.names = F, quote = F)



################################################################################

rf_features_400<-rownames(rf_imp_sort)[1:400]
rf_features_mod_400 <- sapply(strsplit(rf_features_400, "\\."), "[", 1)
write.csv(as.matrix(rf_features_mod_400), "rf_features_mod_400.txt", row.names = F, quote = F)

#gProfiler identifies a greatest number of official gene symbols
gProfiler_400<-read.csv("gProfiler_400.csv", sep=",")
symbols_gProfiler_400 <- gProfiler_400$name
write.csv(as.matrix(symbols_gProfiler_400), "symbols_RF_gProfiler_400.txt", row.names = F, quote = F)

###########################################################################à
rf_features_all<-rownames(rf_imp_sort)
rf_features_mod_all <- sapply(strsplit(rf_features_all, "\\."), "[", 1)
write.csv(as.matrix(rf_features_mod_all), "rf_features_mod_all.txt", row.names = F, quote = F)

#gProfiler identifies a greatest number of official gene symbols
gProfiler_all<-read.csv("gProfiler_all.csv", sep=",")
symbols_gProfiler_all <- gProfiler_all$name
write.csv(as.matrix(symbols_gProfiler_all), "symbols_RF_gProfiler_all.txt", row.names = F, quote = F)




