# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Gene Set Enrichment Analysis on differential gene expression results
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@ BiocManager::install("fgsea")
# library(fgsea)
library(msigdbr)
library(tidyverse) # includes ggplot2, for data visualisation. dplyr, for data manipulation.
library(RColorBrewer) # for a colourful plot
library(ggsci)
library(ggplot2)



# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Decide what genes you want to examine for enrichment
# @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# The way it works is, you need to give fgsea a named vector with the rankings and the genes symbols as names.


# ////////////////////////////////////
# 1. shared (cetacean and human)
# ////////////////////////////////////
them.genes <- read.delim2("the.intersect.genes.txt",header=FALSE)
class(them.genes)
them.genes <- as.vector(them.genes$V1) # 61
# write_tsv( genes.human,file = "human.tsv",na = "NA",append = FALSE,quote = "none") # HU_vs_P
# write_tsv( genes.cet,file = "whale.tsv",na = "NA",append = FALSE,quote = "none") # WH_vs_P
load.tsv.with.log.FC <- read.delim2("WH_vs_P.tsv",header=TRUE) 
head(load.tsv.with.log.FC) # gene = feature
# only keep the ones matching intersect
length(load.tsv.with.log.FC$feature) # 423
source("SUB.GSEA.R")

# ////////////////////////////////////
# 2. cetacean-specific DEGs
# ////////////////////////////////////
them.genes <- read.delim2("whale_vs_PetHu_the.intersect.genes.txt",header=FALSE)
class(them.genes)
them.genes <- as.vector(them.genes$V1) # 326 genes
#
load.tsv.with.log.FC <- read.delim2("WH_vs_HU.tsv",header=TRUE) 
head(load.tsv.with.log.FC) # gene = feature
# only keep the ones matching intersect
length(load.tsv.with.log.FC$feature) # 410
source("SUB.GSEA.R")




