library(Seurat)
library(presto)
library(dplyr)


# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# decide if we want to run for CM0 only
sub.set.CM0 <- "no"
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@ head(integrated_seurat)
# Group
# Celltype


remove(pairwise_comparisons)
# Perform specific pairwise comparisons
pairwise_comparisons <- function(integrated_seurat) {
  results_list <- list()
  
  # H vs P comparison
  cells_hp <- WhichCells(integrated_seurat, expression = Group %in% c("WH", "HU"))
  cells_hCM0 <- WhichCells(integrated_seurat, expression = seurat_clusters %in% c("0"))
  
  #@ if(sub.set.CM0 == "no") {    obj_hp <- subset(integrated_seurat, cells = cells_hp) }
  obj_hp <- subset(integrated_seurat, cells = cells_hp)
  if(sub.set.CM0 == "yes") { obj_hp <- subset(obj_hp, cells = cells_hCM0) }
  de_hp <- wilcoxauc(obj_hp, group_by = 'Group')
  de_hp <- de_hp %>% 
    filter(group == "WH") %>%  # This gives H vs P (H as reference)
    mutate(comparison = "WH_vs_HU",
           group1 = "WH", 
           group2 = "HU")
  results_list[["WH_vs_HU"]] <- de_hp
  
  # WH vs P comparison
  cells_whp <- WhichCells(integrated_seurat, expression = Group %in% c("WH", "P"))
  cells_wCM0 <- WhichCells(integrated_seurat, expression = seurat_clusters %in% c("0"))
  # class(integrated_seurat) # SeuratObject
  # 
  obj_whp <- subset(integrated_seurat, cells = cells_whp)
  # if(sub.set.CM0 == "no") {obj_whp <- subset(integrated_seurat, cells = cells_whp)}
  # class(obj_whp) # SeuratObject
  if(sub.set.CM0 == "yes") { obj_whp <- subset(obj_whp, cells = cells_wCM0) }
  
  
  de_whp <- wilcoxauc(obj_whp, group_by = 'Group')
  de_whp <- de_whp %>% 
    filter(group == "WH") %>%  # This gives WH vs P (WH as reference)
    mutate(comparison = "WH_vs_P",
           group1 = "WH", 
           group2 = "P")
  results_list[["WH_vs_P"]] <- de_whp
  
  return(bind_rows(results_list))
}

# Run the analysis
pairwise_results <- pairwise_comparisons(integrated_seurat)
#@ head(pairwise_results)
#@ length((pairwise_results$feature)) # 100180

# ~~~~~~~~~

#  lenient = 0.25,    # ~1.2-fold change
#   moderate = 0.58,   # ~1.5-fold change (recommended starting point)
# strict = 1.0,      # 2-fold change
# very_strict = 2.0  # 4-fold change





# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# we could filter for UP *and* down-regulated too, but here looking for protein that may promote resiliance
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Filter for significant results
logFC.cutoff <- 0.58 # 2^5=32-fold  2^0.58
p.cutoff <- 0.05
# testing was 0.05 and 0.5
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# logFC padj
class(pairwise_results) # df 
length ( 
  which(pairwise_results$comparison == "WH_vs_HU" & pairwise_results$logFC >= logFC.cutoff & pairwise_results$padj <= p.cutoff)
) # 529

length ( 
  which(pairwise_results$comparison == "WH_vs_P" & pairwise_results$logFC >= logFC.cutoff & pairwise_results$padj <= p.cutoff)
) # 423

# ////////////////
# WRITE TO FILE
# ////////////////
genes.human <- pairwise_results[which(pairwise_results$comparison == "WH_vs_HU" & pairwise_results$logFC >= logFC.cutoff & pairwise_results$padj <= p.cutoff),]
genes.cet <- pairwise_results[which(pairwise_results$comparison == "WH_vs_P" & pairwise_results$logFC >= logFC.cutoff & pairwise_results$padj <= p.cutoff),]

class(pairwise_results)
# write
library(readr)

# not filtered
#@ write_tsv( pairwise_results[which(pairwise_results$group == "HU"),],file = "human.xlsx",na = "NA",append = FALSE,quote = "none")
#@ write_tsv( pairwise_results[which(pairwise_results$group == "WH"),],file = "whale.xlsx",na = "NA",append = FALSE,quote = "none")
write_tsv( genes.human,file = "WH_vs_HU.tsv",na = "NA",append = FALSE,quote = "none") # WH_vs_HU
write_tsv( genes.cet,file = "WH_vs_P.tsv",na = "NA",append = FALSE,quote = "none") # WH_vs_P


length(intersect(genes.cet$feature,genes.human$feature)) #61
# OK, do gene enrichment on these
the.intersect <- (intersect(genes.cet$feature,genes.human$feature)) # 
write(the.intersect, file = "whale_vs_PetHu_the.intersect.genes.txt",
      ncolumns = if(is.character(the.intersect)) 1 else 5,
      append = FALSE, sep = " ")


# PPPPPPPPPPPPPP
# DOWN VS PIG
# PPPPPPPPPPPPPP
# genes.human.down <- pairwise_results[which(pairwise_results$comparison == "HU_vs_P" & pairwise_results$logFC <= -(logFC.cutoff) & pairwise_results$padj <= p.cutoff),]
# genes.cet.down <- pairwise_results[which(pairwise_results$comparison == "WH_vs_P" & pairwise_results$logFC <= -(logFC.cutoff) & pairwise_results$padj <= p.cutoff),]
# write_tsv( genes.human.down,file = "human_down.tsv",na = "NA",append = FALSE,quote = "none")
# write_tsv( genes.cet.down,file = "whale_down.tsv",na = "NA",append = FALSE,quote = "none")
# length(intersect(genes.human.down$feature,genes.cet.down$feature)) # 79
# # OK, do gene enrichment on these
# the.intersect <- (intersect(genes.human.down$feature,genes.cet.down$feature)) # 294
# write(the.intersect, file = "the.intersect.genes.down.txt",
#       ncolumns = if(is.character(the.intersect)) 1 else 5,
#       append = FALSE, sep = " ")
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~



