# for faster Dimensionality reduction
#@ install.packages('BiocManager')
#@ BiocManager::install('glmGamPoi')
library(BiocManager)
library(glmGamPoi)
# need 
#@ install.packages('BiocManager')
#@ BiocManager::install('multtest')
#@ install.packages('metap')
library(multtest)
library(metap)
library(Seurat)
library(SeuratObject)
library(biomaRt)  # For ortholog mapping
library(BiocFileCache)
library(dplyr)    # For data manipulation
library(ggplot2)  # For plotting
library(Nebulosa)

# Set a seed for reproducibility
set.seed(123)


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# LOAD INTEGRATED DATA FILES
# will obtain R object files
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# /nas/642/WorkDir/FW2024N000/03.Merge/03. CellType/CellType.final.rds
# /nas/642/WorkDir/FW2024N000/03.Merge/04.Subtype/01.CM/CM_FindClusters_sub.integrated_re0.5_dims50.rds
# /nas/64t2/WorkDir/FW2024N000/03.Merge/04.Subtype/03.FB/FB_FindClusters_subset.ob_v1223.rds
# /nas/64t2/WorkDir/FW2024N000/03.Merge/04.Subtype/02.EC/EC_FindClusters_subset.ob.rds

# Cell types
CellType.final <- readRDS("./data/CellType.final.rds")

# subsets 
CM_FindClusters_sub.integrated_re0.5_dims50 <- readRDS("./data/CM_FindClusters_sub.integrated_re0.5_dims50.rds")
FB_FindClusters_subset.ob_v1223 <- readRDS("./data/FB_FindClusters_subset.ob_v1223.rds")
EC_FindClusters_subset.ob <- readRDS("./data/EC_FindClusters_subset.ob.rds")
# #########################################################


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# LOAD AND REPRODUCE UMAP
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
integrated_seurat <- CM_FindClusters_sub.integrated_re0.5_dims50
head(integrated_seurat)
dim(integrated_seurat) # 2000 18647

# how many orthologs?
# Genes in the integrated assay
integrated_genes <- rownames(GetAssayData(integrated_seurat, assay = "integrated"))
# Count orthologs in this reduced set
num_ortho_final <- length(integrated_genes) # 2000
# huh
# Integration Reduces Gene Set: Only a subset (2000-3000) of variable genes, including some orthologs, are used for integration.
# For Downstream Analysis: Remember that the "integrated" assay only contains the integration features. For differential expression on all genes, switch back to the "RNA" assay:!!!
integrated_genes <- rownames(GetAssayData(integrated_seurat, assay = "RNA")) # pre-integration!
# Count orthologs in this reduced set
num_ortho_final <- length(integrated_genes) # 50090 ... includes non-coding genes + species-specific genes ...

# Run UMAP and cluster
integrated_seurat <- RunUMAP(integrated_seurat, reduction = "pca", dims = 1:30)
integrated_seurat <- FindNeighbors(integrated_seurat, reduction = "pca", dims = 1:30)
integrated_seurat <- FindClusters(integrated_seurat, resolution = 0.8)  # Higher res for complex data

# Visualize
# instead of Species ... Group!
p1 <- DimPlot(integrated_seurat, group.by = "Group", pt.size = 0.5) + 
  ggtitle("Species Origin")
p2 <- DimPlot(integrated_seurat, group.by = "seurat_clusters", label = TRUE, pt.size = 0.5) + 
  ggtitle("Cell Clusters")
p1 | p2  # Side-by-side plots


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Differential Expression Analysis with Three Species
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
DefaultAssay(integrated_seurat) <- "RNA" # important -- active assay being set to another modality (e.g CITEseq, ATAC, etc).
integrated_seurat <- NormalizeData(integrated_seurat)

# ////////////////////////////////////
# 1. shared (cetacean and human)
# ////////////////////////////////////
source("SUB.DEG_shared.R")


# ////////////////////////////////////
# 2. cetacean-specific DEGs
# ////////////////////////////////////
source("SUB.DEG_cetacean.R")


