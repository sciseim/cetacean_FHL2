# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# HEAT MAP
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
library(paletteer)
my.colors = colorRampPalette(c(paletteer_d("ggsci::nrc_npg")[1:3]))(100)
# or create custom NPG-like colors
npg_colors <- c(
  "#E64B35",  # Red
  "#4DBBD5",  # Cyan
  "#00A087",  # Teal
  "#3C5488",  # Blue
  "#F39B7F",  # Peach
  "#8491B4",  # Lavender
  "#91D1C2",  # Mint
  "#DC0000",  # Bright red
  "#7E6148",  # Brown
  "#B09C85"   # Tan
)



# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Violin plots of selected DEG genes
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
VlnPlot(integrated_seurat, 
        features = c("FHL2", "LDB3"), 
        group.by = "Group",
        pt.size = 0,
        assay = "RNA") + NoLegend()

# Dot plot for cluster markers across species
DotPlot(integrated_seurat,
        features = c("FHL2", "LDB3"),
        group.by = "Group",
        assay = "RNA") + 
  RotatedAxis()


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Heat map 
# ... generates heatmap.pdf
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

# SingleCellComplexHeatMap
# https://cran.r-project.org/web/packages/SingleCellComplexHeatMap/vignettes/SingleCellComplexHeatMap.html
#@ if (!require("BiocManager", quietly = TRUE))
#@   install.packages("BiocManager")
#@ BiocManager::install("ComplexHeatmap")
#@ devtools::install_github("FanXuRong/SingleCellComplexHeatMap")
library(SingleCellComplexHeatMap)

# NOTE
# Color Intensity: Represents the scaled expression level of each gene
# Circle Size: Represents the percentage of cells expressing each gene


# ##########################
# decide on genes to plot
# ##########################

# 1. many genes
gene_mapping <- NULL # if no custom
cell.borders = FALSE
the.max.circle <- 1
#
#
features <- the.intersect # gene list # whale-only
class(features)
#
# or a list from a Venn
#@ features <- read.delim2(file="Pig vs Others_the.intersect.genes ALL.txt", header=FALSE) # 61 SHARED 
#@ features <- as.vector(features$V1)
#
desired_order <- features
the.width = 6
the.heigth = 10 
the.max.circle <- 1
the.cluster_cells <- TRUE # groups ... 
source("SUB.plot_snRNAseq_heatmap.R")

# 2. selected genes
the.clustering <- "complete" # or = "complete"
features = c("ACSL3","ACSL6","FAR2","LAMA2.1","GAD2","SLC6A13","NELL1") # selected genes
desired_order <- features
#
#@ features = c("LAMA2.1","GAD2","SLC6A13","NELL1") # selected genes
# Create a mapping for a subset of genes
gene_mapping <- c(
  "FAR2" = "FAR2 Fatty Acyl-CoA Reductase 2",
  "NELL1" = "NELL1 (neural epidermal growth factor-like 1)",
  "ACSL6" = "ACSL6 Acyl-CoA synthetase long-chain family member 6",
  "LAMA2.1" = "LAMA2 (laminin alpha 2)",
  "GAD2" = "GAD2 (glutamate decarboxylase 2)",
  "ACSL3" = "ACSL6 Acyl-CoA synthetase long-chain family member 3",
  "SLC6A13" = "SLC6A13 / GAT2 (GABA transporter 2)"
)
cell.borders = FALSE
the.width = 4
the.heigth = 4 
the.max.circle <- 2.5
the.cluster_cells <- TRUE # groups ... 
gene_mapping <- NULL # if no custom NULL
source("SUB.plot_snRNAseq_heatmap.R")
