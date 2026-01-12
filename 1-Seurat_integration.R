# Seurat integration
library(dplyr)
library(Seurat)
library(patchwork)
setwd("/03.Merge/01.QC")

outdir <- "/03.Merge"
################################ input 1 : filtered_feature_bc_matrix################################
infile = "/01.CellRanger/P1/run_count_P1/outs/filtered_feature_bc_matrix,
  /01.CellRanger/P2/run_count_P2/outs/filtered_feature_bc_matrix,
  /6CloupeFile/WH1/filtered_feature_bc_matrix,
  /6CloupeFile/WH2/filtered_feature_bc_matrix,
  /HU1/run_count_HU1/outs/filtered_feature_bc_matrix,
  /HU2/run_count_HU2/outs/filtered_feature_bc_matrix,
  /HU3/run_count_HU3/outs/filtered_feature_bc_matrix"

samplenameL = "P1,P2,WH1,WH2,HU1,HU2,HU3")
obj.list=list()
file <- unlist(strsplit(infile,','))
nameL <- unlist(strsplit(samplenameL,','))
len <- length(file)

################################ QC ################################
for (i in 1:len){
  Data <- Read10X(data.dir = file[i] )
  samplename <- nameL[i]
  data <- CreateSeuratObject(counts = Data, project = samplename)
  data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT-")
  data[["percent.rb"]] <- PercentageFeatureSet(data, pattern = "^RP[SL]")
  write.table(data@meta.data,paste(outdir,'/',samplename,'_row_allBarcode.xls',sep=''),quote=F,sep='\t',col.names = NA)
  pdf(paste(outdir,'/',samplename,'_row_QC.pdf',sep=''),onefile=F)
  p<-VlnPlot(data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.rb"), ncol = 4,pt.size=0.1)
  print(p)
  dev.off()
  data <- NormalizeData(data, verbose = FALSE,normalization.method = "LogNormalize",scale.factor = 10000)
  data <- FindVariableFeatures(data, selection.method = "vst",  verbose = FALSE,nfeatures = 2000)
  dim(data)
  obj.list[[i]] <- data
  print(obj.list)
}

#merge all samples obj
merge.ob = merge(obj.list[[1]], obj.list[-1])
#merge.ob = merge(obj.list)
rm(obj.list)
gc()



merge.ob$Sample =merge.ob@meta.data$orig.ident



################################ QC ################################
obj.list=list()
for (i in 1:len){
  Data <- Read10X(data.dir = file[i] )
  samplename <- nameL[i]
  data <- CreateSeuratObject(counts = Data, project = samplename)
  data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT-")
  data[["percent.rb"]] <- PercentageFeatureSet(data, pattern = "^RP[SL]")
  data <- subset(data, subset = nCount_RNA > 2000 & nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 0.5 & percent.rb <5)
  write.table(data@meta.data,paste(outdir,'/',samplename,'_filter_allBarcode.xls',sep=''),quote=F,sep='\t',col.names = NA)
  pdf(paste(outdir,'/',samplename,'_filter_QC.pdf',sep=''),onefile=F)
  p <- VlnPlot(data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.rb"), ncol = 4,pt.size=0.1)
  print(p)
  dev.off()
  data <- NormalizeData(data, verbose = FALSE,normalization.method = "LogNormalize",scale.factor = 10000)
  data <- FindVariableFeatures(data, selection.method = "vst",  verbose = FALSE,nfeatures = 2000)
  dim(data)
  obj.list[[i]] <- data
  print(obj.list)
}


################################ IntegrateData ################################
setwd("/03.Merge/02.FindClusters")
#FindIntegrationAnchors,IntegrateData:Handling batch effects
# select features that are repeatedly variable across datasets for integration
features <- SelectIntegrationFeatures(object.list = obj.list)
the.anchors <- FindIntegrationAnchors(object.list = obj.list, dims = 1:50, anchor.features = features)
# this command creates an 'integrated' data assay
the.integrated <- IntegrateData(anchorset = the.anchors, dims = 1:10,k.weight = 10) 

################################ IntegrateData ################################
print(the.integrated@version)
saveRDS(the.integrated,"IntegrateData.rds")