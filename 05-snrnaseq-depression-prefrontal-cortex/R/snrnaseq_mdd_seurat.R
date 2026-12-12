library(tidyverse)
library(biomaRt)
library(GEOquery)
library(Seurat)
library(clustifyr)
library(cowplot)
library(patchwork)
library(metap)
library(enrichR)
# setwd() removed: run from the project folder (paths below are relative)
datasets <- read_tsv("sc_studies_database_04_2022.tsv")
index<-grep("Major depressive disorder", datasets$Disease, value=F)
mydata <- datasets[index,]
mydata


# For output from CellRanger < 3.0
#data_dir <- 'Data'  # GEO GSE144136 files (see README)
#list.files(data_dir) # Should show barcodes.tsv, genes.tsv, and matrix.mtx
#expression_matrix <- Read10X(data.dir = data_dir, cell.column = 2)
#seurat_object = CreateSeuratObject(counts = data_dir, assay = "RNA")

MM <- Matrix::readMM("Data/matrix.mtx.gz")
features <- read_csv("Data/genes.csv")      # genes ( 30062 )
barcodes <- read_csv("Data/cells.csv")      # cells ( 78886 )
rownames(MM) <- features$x
colnames(MM) <- barcodes$x


#SELECT 2 CONTROL SAMPLES (n° 7 and 19) AND 2 SUICIDES (10 and 32)
idx_ctrl <- grep("Control", barcodes$x) # indexes of control cells
idx_suicide <- grep("Suicide", barcodes$x) # indexes of suicide cells

length(idx_ctrl) # 35212 Control
length(idx_suicide) # 43674 Suicide

ctr7 <- grep("\\.7_Control", barcodes$x)          # 2487 cells
ctr19 <- grep("\\.19_Control", barcodes$x)        # 2630 cells
suicide10 <- grep("\\.10_Suicide", barcodes$x)    # 2511 cells
suicide32 <- grep("\\.32_Suicide", barcodes$x)    # 2523 cells
MM_subset<-MM[,c(ctr7, ctr19, suicide10, suicide32)]  # 30062 genes x 10151 cells

mydata <- CreateSeuratObject(MM_subset)
mydata #30062 genes x 10151 cells

rm(MM)

#mydata@meta.data[["orig.ident"]] <- "ba9"
View(mydata@meta.data)

mydata[["sample"]]<-sapply(strsplit(sapply(strsplit(rownames(mydata@meta.data), "\\."), "[", 2), "\\_"), "[", 1)
mydata[["type"]] <- sapply(strsplit(sapply(strsplit(rownames(mydata@meta.data), "\\."), "[", 2), "\\_"), "[", 2)
mydata[["barcode"]] <- sapply(strsplit(sapply(strsplit(rownames(mydata@meta.data), "\\."), "[", 2), "\\_"), "[", 4)
View(mydata@meta.data)

# Visualize the number of cell counts per sample
mydata@meta.data %>%
  ggplot(aes(x=sample, fill=sample)) +
  geom_bar() +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("NCells")+theme(text = element_text(size = 17))


Idents(mydata) <- "type"

#------------------------------ QC & FILTERING --------------------------------------------------

# 1) Mithocondrial genes (not present)
ensembl <- useMart(biomart="ensembl",dataset="hsapiens_gene_ensembl")
filters = listFilters(ensembl)
attributes = listAttributes(ensembl)

# Find basic annotation for all genes 
gene_annotations <- getBM(attributes=c("ensembl_gene_id", "external_gene_name", "chromosome_name" ,"gene_biotype", "description", "entrezgene_id"),
                    filters="external_gene_name", values=features$x, mart=ensembl)
View(gene_annotations)

#See all values of an attribute
searchFilterOptions(mart = ensembl, filter = "chromosome_name")
#Search for MT genes in my feauture list (not present)
unique(gene_annotations$chromosome_name)

# 2) Number of cells per condition and samples
mydata[[]] %>% ggplot(aes(x=sample, fill=sample))+geom_bar()+ggtitle("N cells by sample")
mydata[[]] %>% ggplot(aes(x=type, fill=type))+geom_bar()+ggtitle("N cells by condition")

# 3) Filtering
VlnPlot(mydata, group.by = "type", features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size = 0.03) 
FeatureScatter(mydata, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

mydata <- subset(mydata, nFeature_RNA>600)


VlnPlot(mydata, group.by = "type", features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size = 0.03)
FeatureScatter(mydata, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "type")+theme(text = element_text(size = 20))


save(mydata, file="Data/1_filtered_seurat.RData")
load("Data/1_filtered_seurat.RData")

#----------------------------------- CELL CYCLE --------------------------------------------------

seurat_phase <- NormalizeData(mydata)

# Load cell cycle markers
load("Data/cycle.rda")

# Score cells for cell cycle
seurat_phase <- CellCycleScoring(seurat_phase, 
                                 g2m.features = g2m_genes, 
                                 s.features = s_genes)
View(seurat_phase[[]])

seurat_phase <- FindVariableFeatures(seurat_phase, verbose = FALSE)  # Identify the most variable genes
seurat_phase <- ScaleData(seurat_phase)   # Scale the counts
seurat_phase <- RunPCA(seurat_phase)
DimPlot(seurat_phase, reduction = "pca", group.by= "Phase", pt.size = 0.5)+theme(text = element_text(size = 17))
DimPlot(seurat_phase, reduction = "pca", group.by= "Phase", split.by = "Phase", pt.size=0.5)+theme(text = element_text(size = 17))
#We do not see large differences due to cell cycle phase. Based on this plot, 
#we would not regress out the variation due to cell cycle.

#---------------------------------------------------------------------------------------------

seurat_list <- SplitObject(mydata, split.by = "type")

seurat_list$Control@meta.data$orig.ident <- "Control"
seurat_list$Suicide@meta.data$orig.ident <- "Suicide"


# NORMALIZE and identify VARIABLE FEATURES for each dataset independently
seurat_list <- lapply(X = seurat_list, FUN = SCTransform)


save(seurat_list, file="Data/2_seurat_list.RData")
load("Data/2_SCT_seurat_list.RData")

#------------------------------ INTEGRATION --------------------------------------------------

# SELECT TOP 5000 FEATURES (GENES) HIGHLY VARIABLE IN BOTH DATASETS
integr_features <- SelectIntegrationFeatures(seurat_list, nfeatures=4000)
head(integr_features)

seurat_list <- PrepSCTIntegration(object.list = seurat_list, anchor.features = integr_features)
# ANCHORS (cross-dataset pairs of CELLS that are in a MATCHED biological state) are identified 
# using the FindIntegrationAnchors() function, which takes a list of Seurat objects as input. 
#Anchors should have the same level of gene expression (considered as house keeping genes), so
#every observed difference among different datasets should be corrected.

integr_anchors <- FindIntegrationAnchors(seurat_list, normalization.method = "SCT",
                                         anchor.features = integr_features)

integr_anchors@anchors %>% head()

# Integration
integrated <- IntegrateData(anchorset = integr_anchors, normalization.method = "SCT",)

DefaultAssay(integrated)

#Save integrated dataset
saveRDS(integrated, "Data/integrated.rds")
integrated <- readRDS("Data/integrated.rds")

#------------------------------------------ CLUSTERING --------------------------------------

#---------------------------- WITHOUT INTEGRATION to identify batch effects -----------------------------------------------
DefaultAssay(integrated) <- "RNA"

integrated <- ScaleData(integrated,verbose=F,features = integr_features)
integrated <- RunPCA(integrated, npcs=50, features = integr_features, verbose = F)

ElbowPlot(integrated, ndims=50)
VizDimLoadings(integrated, dims = 1:2, reduction = "pca")

DimPlot(integrated, reduction = "pca", group.by = "type", dims = c(1,2))
DimHeatmap(integrated, dims = 1:2, 
           cells = 2000, 
           balanced = TRUE)

integrated <- RunUMAP(integrated, dims = 1:30)
integrated <- FindNeighbors(integrated, dims = 1:30)
integrated <- FindClusters(integrated, resolution = c(0.5, 0.6, 0.8, 1.2))

View(integrated@meta.data)


DimPlot(integrated, reduction = "umap",label=F, group.by = "type", pt.size = 0.5, shuffle=T) + ggtitle("Non integrated")+ theme(axis.text = element_text(size = 15), 
                                                                                                                                  legend.text = element_text(size=15))
DimPlot(integrated, reduction = "umap",label=F, group.by = "sample", pt.size = 0.5) + ggtitle("UMAP - Non integrated - 0.6")



#--------------------------------  WITH INTEGRATION -----------------------------------------
DefaultAssay(integrated) <- "integrated"

integrated <- RunPCA(integrated, npcs=50,verbose=F,features = integr_features)

ElbowPlot(integrated, ndims=50)+ theme(axis.text = element_text(size = 15))+geom_vline(xintercept = 30, col="red")
DimHeatmap(integrated, dims = c(25,30),ncol = 2,
           cells = 2000,
           balanced = TRUE)

integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:30)
integrated <- FindNeighbors(integrated, reduction = "pca", dims = 1:30)
integrated <- FindClusters(integrated, resolution = 1.2)

DimPlot(integrated, reduction = "umap", group.by = "type", shuffle=T, pt.size=0.5)+ggtitle("Integrated")+ theme(axis.text = element_text(size = 15), 
                                                                                                          legend.text = element_text(size=15))
DimPlot(integrated, reduction = "umap", group.by = "sample", shuffle=T)+ggtitle("Integrated")

DimPlot(integrated, reduction = "umap", label = T, label.size = 5, pt.size=0.5)+ggtitle("UMAP - Integrated - 1.2")+theme(axis.text = element_text(size = 15))
DimPlot(integrated, reduction = "umap", split.by = "type", label = T, label.size = 5, pt.size=0.5)+ ggtitle("UMAP - Integrated - 1.2")


#---------------------------------------- ANNOTATION -------------------------------------

ref_marker_genes <- read.table("marker_genes.tsv", header = T)

ref_marker_genes$value<-ref_marker_genes$marker
ref_marker_wide<-pivot_wider(ref_marker_genes,names_from = cell_type, values_from = marker,values_fill=NA)
ref_marker_wide$value<-NULL
ref_marker_list<-split(as.matrix(ref_marker_wide), rep(1:ncol(ref_marker_wide), each = nrow(ref_marker_wide)))
names(ref_marker_list)<-colnames(ref_marker_wide)

ref_marker_list<-lapply(ref_marker_list, function(x) x[!is.na(x)]) 


#This function returns matrix of numeric values, clusters from input as row names, 
#cell types from marker_list as column names.
clustify_list_res <- clustify_lists(
  input = integrated@assays$RNA@counts,       # matrix of normalized single-cell RNA-seq counts
  metadata = integrated@meta.data,            # meta.data table containing cell clusters
  cluster_col = "seurat_clusters",     # name of column in meta.data containing cell clusters
  marker = ref_marker_list,                   # list of known marker genes
  metric = "posneg"                           # test to use for assigning cell types: pct = percentage of marker expression; 'jaccard' metric; 'posneg' metric in case of uneven marker genes.
)


# View as heatmap
plot_cor_heatmap(
  cor_mat = clustify_list_res,     # matrix of correlation coefficients from clustify_lists()
  cluster_rows = T,            # cluster by row?
  cluster_columns = F,         # cluster by column?
  legend_title = "% expressed"     # title of heatmap legend
)

# Call cell types: get best calls for each cluster
clustify_list_res2 <- cor_to_call(
  cor_mat = clustify_list_res,              # matrix correlation coefficients
  cluster_col = "seurat_clusters"  # name of column in meta.data containing cell clusters
)
View(clustify_list_res2)

# Insert into original metadata as "list_type" column
meta2 <- call_to_metadata(
  res = clustify_list_res2,                          # data.frame of called cell type for each cluster
  metadata = integrated@meta.data,                   # original meta.data table containing cell clusters
  cluster_col = "seurat_clusters",                   # name of column in meta.data containing cell clusters
  rename_prefix = "list_CellTypesClustifyR"          # set a prefix for the new column
)


integrated@meta.data <- meta2 #substitute old metadata with the new one with additional columns

Idents(integrated) <- integrated@meta.data$list_CellTypesClustifyR_type
DimPlot(integrated, reduction = "umap",group.by = "list_CellTypesClustifyR_type",combine = TRUE, pt.size = 0.5) + theme(axis.text = element_text(size = 15))+
  ggtitle("Annotated major cell types")

# Add UMAP coordinate to a table containing all the metadata
integrated_metadata<-cbind(integrated@meta.data, integrated@reductions$umap@cell.embeddings)

# Overlay correlation coefficients on UMAPs for the first two cell types
corr_umaps <- plot_cor(
  cor_mat = clustify_list_res,                     # matrix of correlation coefficients from clustifyr()
  metadata = integrated_metadata,              # meta.data table containing UMAP or tSNE data
  data_to_plot = colnames(clustify_list_res)[c(1,3,4,6,7)], # name of cell type(s) to plot correlation coefficients
  cluster_col = "seurat_clusters"    # name of column in meta.data containing cell clusters
)

plot_grid(
  plotlist = corr_umaps,
  rel_widths = c(0.47, 0.53)
)
#------------------------------------------- CLUSTER MARKERS --------------------------------------

#------------------FindConservedMarkers

#Identify markers conserved across conditions in each cluster 
DefaultAssay(integrated) <- "RNA"


# Create function to get conserved markers for any given cluster 
GetConservedMarkers <- function(cluster){ 
  FindConservedMarkers(integrated, 
                       ident.1 = cluster, 
                       grouping.var = "type",
                       only.pos=T) %>%
    rownames_to_column(var = "gene") %>% 
    left_join(y = unique(gene_annotations[, c("external_gene_name", "description")]), 
              by = c("gene" = "external_gene_name")) %>%
    cbind(cluster_id = cluster, .)
}

Idents(integrated)
conserved_markers <- map_dfr(c("Excitatory", "Inhibitory", "Oligodendrocytes", "Astrocytes", "OPC"), GetConservedMarkers)

# Extract top 10 positive markers per cluster
top10_conserved_markers <- conserved_markers %>% 
  mutate(avg_fc = (Control_avg_log2FC + Suicide_avg_log2FC) /2) %>% 
  group_by(cluster_id) %>% 
  top_n(n = 10, wt = avg_fc) 

top5_conserved_markers <- conserved_markers %>% 
  mutate(avg_fc = (Control_avg_log2FC + Suicide_avg_log2FC) /2) %>% 
  group_by(cluster_id) %>% 
  top_n(n = 5, wt = avg_fc) 

#--------- Visualization

# Heatmap of first 3 conserved genes for each cluster
DoHeatmap(integrated, features = top5_conserved_markers$gene)+theme(text = element_text(size = 12))
                                                                    

#Interesting marker genes
FeaturePlot(object = integrated, features = c("NRGN", "ERBB4", "MBP", "GFAP", "PTPRZ1"), min.cutoff = "q10", max.cutoff="q90", ncol=3)
DotPlot(integrated, features = top5_conserved_markers$gene, split.by = "type", cols = c("blue", "red"), assay = "integrated")+RotatedAxis()

VlnPlot(integrated, features = c("NRGN", "ERBB4", "MBP", "GFAP", "PTPRZ1"), pt.size = 0)

#----------------------------------- DE between CONDITIONS ------------------------------

Idents(integrated)<-integrated@meta.data[["list_CellTypesClustifyR_type"]]
integrated$annotated_clusters<-integrated@active.ident

integrated$celltype_type <- paste(integrated$annotated_clusters, integrated$type, sep = "_")
integrated$celltype <- Idents(integrated)
Idents(integrated) <- "celltype_type"

#Excitatory neurons
excit_suicide_markers <- FindMarkers(integrated, ident.1 = "Excitatory_Suicide", ident.2 = "Excitatory_Control", min.diff.pct = 0.2)
excit_suicide_markers <- excit_suicide_markers %>% 
  arrange(desc(avg_log2FC))
  

View(excit_suicide_markers)
FeaturePlot(integrated, features = rownames(excit_suicide_markers)[1:3], split.by = "type", max.cutoff = 5, 
            cols = c("grey", "red"))
VlnPlot(integrated, features = rownames(excit_suicide_markers)[1:10], group.by = "type",
        pt.size = 0, ncol = 5, assay = "SCT")

#Inhibitory
inhib_suicide_markers <- FindMarkers(integrated, ident.1 = "Inhibitory_Suicide", ident.2 = "Inhibitory_Control", min.diff.pct = 0.2)
inhib_suicide_markers <- inhib_suicide_markers %>% 
  arrange(desc(avg_log2FC))

#Oligodendrocytes
olig_suicide_markers <- FindMarkers(integrated, ident.1 = "Oligodendrocytes_Suicide", ident.2 = "Oligodendrocytes_Control", min.diff.pct = 0.2)
olig_suicide_markers <- olig_suicide_markers %>% 
  arrange(desc(avg_log2FC))

#OPC
OPC_suicide_markers <- FindMarkers(integrated, ident.1 = "OPC_Suicide", ident.2 = "OPC_Control", min.diff.pct = 0.2)
OPC_suicide_markers <- OPC_suicide_markers %>% 
  arrange(desc(avg_log2FC))

#Astrocytes
astro_suicide_markers <- FindMarkers(integrated, ident.1 = "Astrocytes_Suicide", ident.2 = "Astrocytes_Control", min.diff.pct = 0.2)
astro_suicide_markers <- astro_suicide_markers %>% 
  arrange(desc(avg_log2FC))
#------------------------ Enrichment Analysis (enrichR)

enrichr_db <- enrichR::listEnrichrDbs()
db <- c("PanglaoDB_Augmented_2021", "DisGeNET")

enrich_excitatory <- enrichr(genes = rownames(excit_suicide_markers), databases = db)
plotEnrich(enrich_excitatory$PanglaoDB_Augmented_2021, showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value" )

enrich_inhibitory <- enrichr(genes = rownames(inhib_suicide_markers), databases = db)
plotEnrich(enrich_inhibitory$DisGeNET, showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value" )

enrich_oligo <- enrichr(genes = rownames(olig_suicide_markers), databases = db)
plotEnrich(enrich_oligo$DisGeNET, showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value" )

enrich_OPC <- enrichr(genes = rownames(OPC_suicide_markers), databases = db)
plotEnrich(enrich_OPC$DisGeNET, showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value" )

enrich_astro <- enrichr(genes = rownames(astro_suicide_markers), databases = db)
plotEnrich(enrich_astro$DisGeNET, showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value" )
