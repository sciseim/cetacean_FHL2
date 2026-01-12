# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# rank
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# names.use <- names(df)[!(names(df) %in% them.genes)] # if set symbols as row.names``
names.use <- load.tsv.with.log.FC$feature[!(load.tsv.with.log.FC$feature %in% them.genes)]
library(tidyverse)
df.subset <- load.tsv.with.log.FC %>% filter(feature %in% them.genes)
# genes with a large FC but non-significant
class(df.subset$logFC)
df.subset$logFC <- as.numeric(df.subset$logFC)
df.subset$pval <- as.numeric(df.subset$pval)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# COULD CHANGE 0 TO A SMALL NUMBER BEFORE RANKING
# so, change 0 to this before ranking
# the smallest number that R can represent is 2.225074e-308
# Excel: =IF(G2=0,2.225074E-308,G2)
test <- df.subset$pval
test[test == 0] <- 2.225074e-308
df.subset$pval[df.subset$pval == 0] <- 2.225074e-308
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

rankings <- sign(df.subset$logFC)*(-log10(df.subset$pval)) # we will use the DEG P values for ranking
names(rankings) <- df.subset$feature # genes as names#
head(rankings)
rankings <- sort(rankings, decreasing = TRUE) # sort genes by ranking
plot(rankings)
# Another note on rankings… You can just use the log2(fold-change) as a ranking – but it will not take into account genes with a large fold change but non-significant. However, if you have already selected your significant genes, this may be a good option.
# fgsea() does not accept non-finite numbers as rankings, so we need to fix that.
# Some genes have such low p values that the signed pval is +- inf, we need to change it to the maximum * constant to avoid problems with fgsea
max_ranking <- max(rankings[is.finite(rankings)])
min_ranking <- min(rankings[is.finite(rankings)])
rankings <- replace(rankings, rankings > max_ranking, max_ranking * 10)
rankings <- replace(rankings, rankings < min_ranking, min_ranking * 10)
rankings <- sort(rankings, decreasing = TRUE) # sort genes by ranking
# Let’s have a look at the first 50 genes (if you don’t have many genes you can try with all but since I have 33538 I don’t want it to crash – again).
ggplot(data.frame(gene_symbol = names(rankings)[1:50], ranks = rankings[1:50]), aes(gene_symbol, ranks)) + 
  geom_point() +
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
# plot all 326
ggplot(data.frame(gene_symbol = names(rankings), ranks = rankings), aes(gene_symbol, ranks)) + 
  geom_point() +
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))




# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Run GSEA
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#@ BiocManager::install("Bioconductor/BiocFileCache")
#@ BiocManager::install("HPO.db")
#@ BiocManager::install("MPO.db")
#@ BiocManager::install("pathview")
#@ BiocManager::install("enrichplot")
# install.packages("ggupset")
library(ggupset)
library(clusterProfiler)
library(enrichplot)
# we use ggplot2 to add x axis labels (ex: ridgeplot)
library(ggplot2)
# SET THE DESIRED ORGANISM HERE
organism = "org.Hs.eg.db"
#@ BiocManager::install(organism, character.only = TRUE)
library(organism, character.only = TRUE)
# Prepare Input
original_gene_list <- df.subset$logFC
names(original_gene_list) <- df.subset$feature
gene_list<-na.omit(original_gene_list) # omit any NA values 
gene_list = sort(gene_list, decreasing = TRUE) # sort the list in decreasing order (required for clusterProfiler)

# ALL == check all
gse <- gseGO(geneList=gene_list, 
             ont ="BP", 
             keyType = "SYMBOL", 
             nPerm = 10000, 
             minGSSize = 3, 
             maxGSSize = 800, 
             pvalueCutoff = 1, 
             verbose = TRUE, 
             OrgDb = organism, 
             pAdjustMethod = "BH")
# Check how many pathways now
cat("Pathways found:", nrow(as.data.frame(gse)), "\n") # 



# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# save output table
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# using gseGO
# Format for Cytoscape, EnrichmentMap, etc.
remove(gsego_result)
gsego_result <- gse
class(gse) # gseaResult object
source("FUN.export_gseGO_with_counts.R")
head(gsego_result)

export_gseGO_with_counts(gsego_result, "my_gseGO_counts.tsv")
# what is the difference between p.adjust and qvalue in the table?
# p.adjust (FDR) = Benjamini-Hochberg
# qvalue (Storey's q) 

# In GSEA, nominal p-value is calculated from permutation tests:
# p = (# permutations with ES ≥ observed ES) / (total permutations)

# For example:
# - 1000 permutations total
# - 5 permutations have ES ≥ your observed ES
# - Nominal p-value = 5/1000 = 0.005
# This is stored in the 'pvalue' column




# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# dot plot of enrichment
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
require(DOSE)
dotplot(gse, showCategory=10, split=".sign") + facet_grid(.~.sign)  + scale_y_discrete(labels=function(x) str_wrap(x, width=100))
# Internally, .sign was reserved for the sign of NES (activated for NES > 0 and suppressed for NES < 0). 


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Category Netplot
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# The cnetplot depicts the linkages of genes and biological concepts (e.g. GO terms or KEGG pathways) as a network (helpful to see which genes are involved in enriched pathways and genes that may belong to multiple annotation categories).
# categorySize can be either 'pvalue' or 'geneNum'

# geneNum == GO terms are shown as beige circles, with their size representing the number enriched genes for the term. 
# character value indicating how to size the pathway nodes, where "geneNum" sizes nodes by the number of genes in that pathway, and "pvalue" sizes nodes by the enrichment P-value using the format -log10(pvalue). 
# -log10(0.001) = 3

# create custom NPG-like colors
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
# no grey gridlines
final_plot <- cnetplot(gse, 
                       categorySize = "pvalue",
                       foldChange = gene_list,
                       showCategory = 6) +
  scale_color_gradientn(
    colors = c("#3C5488", "#91D1C2", "#F39B7F", "#E64B35"),
    name = "Fold Change"
  ) +
  scale_fill_npg() +
  theme_minimal(base_size = 10) +
  theme(
    text = element_text(family = "Arial"),
    # plot.background = element_rect(fill = "white", color = NA),
    # panel.background = element_rect(fill = "white"),
    # Remove all gridlines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank()
    
  )
# Save as PDF (Nature prefers vector formats)
ggsave("cnetplot_for_MS.pdf",
       plot = final_plot,
       width = 9,  # cm (single column)
       height = 4,
       device = cairo_pdf,  # Embeds fonts
       dpi = 600)
# Figure4_cnetplot.pdf best one


