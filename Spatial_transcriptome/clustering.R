library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(hdf5r)
library(ggpubr)

library(celldex)
Ref = celldex::MouseRNAseqData()

########load 10x visium data###############


DataPreprocess = function(Seu, method = "SCT",
                          variable.features.n = 3000,
                          variable.features.rv.th = 1.3){
  
  #dir.create(path = sprintf("%s/%s",work_dir,save_figure_dir), showWarnings =F, recursive = T)
  
  
  
  Seu=SCTransform(Seu,assay = "Spatial", verbose = FALSE,variable.features.n = 3000,
                      variable.features.rv.th = 1.3)
  return(Seu)
}




DR_Clustering = function(Seu, PC_nums, cluster_method = 1,resolution,
                         work_dir,save_figure_dir){
  ## cluster_method parameter: Algorithm for modularity optimization
  ## 1 = original Louvain algorithm; 
  ## 2 = Louvain algorithm with multilevel refinement;
  ## 3 = SLM algorithm;
  ## 4 = Leiden algorithm. Leiden requires the leidenalg python.
  dir.create(path = sprintf("%s/%s",work_dir,save_figure_dir), showWarnings =F, recursive = T)
  Seu=RunPCA(object=Seu,assay = "SCT", verbose = FALSE)
  pdf(paste0(save_figure_dir,"/pca-elbowplot.pdf"),width=4,height=4)
  ElbowPlot(Seu)
  dev.off()
  
  
  Seu= FindNeighbors(Seu,reduction = "pca",dims = 1:PC_nums)#####number of pcs
  Seu=FindClusters(Seu,verbose = FALSE,algorithm = cluster_method,resolution = resolution)
  Seu=RunUMAP(Seu,reduction = "pca", dims = 1:PC_nums)
  
  c1= DimPlot(Seu, reduction = "umap", label = TRUE)
  c2=SpatialDimPlot(Seu, label = F, label.size = 3,alpha = 1.5)
  c3=SpatialDimPlot(Seu, label=F)
  c4=SpatialDimPlot(Seu, cells.highlight = CellsByIdentities(object = Seu, idents = c(0,2,4,6,7,8)), 
                    facet.highlight = TRUE, ncol = 3)
  
  ggsave(c2,file=paste0(save_figure_dir,"/Seurat_SNN.pdf"),width=4,height = 4)
  
  pdf(paste0(save_figure_dir,"/sct_result_m.pdf"),width=8,height = 4)
  c1+c2
  dev.off()
  
  ggsave(c4,file=paste0(save_figure_dir,'sct_result_highlight.pdf'),width=6,height=6)
  save(Seu,file=paste0(work_dir,'/clustering_seuratobj.Rdata'))
  return(Seu)
  
}
############################annotation####################################
Annotation = function(Seu, method,work_dir){
  ## method parameter Available options are:
  ## default: singleR [paper] 
  ## scibet [paper]
  ##
  if(method == "singleR"){
    suppressMessages(library(SingleR))
    library(celldex)
    Ref = celldex::MouseRNAseqData()
    
    pred.Seu=SingleR(test=Seu@assays$Spatial@Seu,ref=Ref,
                     labels=Ref$label.main,clusters=Seu@active.ident,
                     fine.tune = T)
    celltype=Seu.frame(clusterID=levels(Seu@meta.Seu$seurat_clusters),
                       SingleRID=pred.Seu$labels)
    write.table(celltype,file=paste0(workdir,"/singler/celltype.csv"),sep=',')
    
    singlerpred=Seu@meta.data$seurat_clusters
    levels(singlerpred)=pred.Seu$labels
    Seu@meta.data$singler=singlerpred
    write.table(Seu@meta.data,sep=',',file=paste0(work_dir,'/singler/annotation_by_singler.csv'))
    pic1=DimPlot(Seu,group.by='singler')
    pic2=SpatialDimPlot(Seu,group.by='singler')
    pdf(paste0(work_dir,'/singler/singler_spatialplot.pdf'),width=4,height=4)
    pic2
    dev.off()
    pdf(paste0(work_dir,'/singler/singler_umap.pdf'),width=4,height = 4)
    pic1
    dev.off()
    saveRDS(Seu,file=paste0(work_dir,'/Singler/Seurat_Seu.rds'))
  }
  if(method == "scibet"){
    dir.create(paste0(work_dir,'./scibet/'))
    suppressMessages(library(tidyverse))
    suppressMessages(library(scibetR))
    
    model=read.csv(paste0(work_dir,'/GSE109774_scibet_core.csv'))
    model=pro.core(model)
    query=t(as.matrix(Seu@assays$Spatial@counts))
    prd=LoadModel_R(model)
    label= prd(query)
    
    Seu@meta.data$scibet=factor(label)
    write.table(Seu@meta.data,file=paste0(work_dir,'/scibet/annotation_by_scibet.csv'),sep=',')
    saveRDS(Seu,file=paste0(work_dir,'/scibet/Seurat_Seu_scibet.rds'))
    ###########pic###################################################
    p1=SpatialDimPlot(object=Seu,group.by = 'scibet')
    p2=DimPlot(Seu,group.by='scibet')
    pdf(paste0(work_dir,'/scibet/scibet_spatailplot.pdf'),width=4,height=4)
    p1
    dev.off()
    pdf(paste0(work_dir,'/scibet/scibet_umap.pdf'),width=4,height=4)
    p2
    dev.off()
    
    
  }
}
DE_analysis = function(object, logFC, adjPvalue,min.pct = 0.25, 
                       work_dir){
    
  dir.create(paste0(work_dir,'/DE'))
  Seu.markers=FindAllMarkers(object=Seu,only.pos = FALSE, min.pct = min.pct,
                             logfc.threshold = logFC)
  DE_markers=Seu.markers[(abs(as.numeric(as.vector(Seu.markers$avg_log2FC)))>logFC &
                            as.numeric(as.vector(Seu.markers$p_val_adj))<adjPvalue),]
  
  write.table(DE_markers,file=paste0(work_dir,'/DE/','DE_marker.csv'),sep=',',row.names=F,quote=F)

  top10 = Seu.markers %>% group_by(cluster) %>% top_n(n=10,wt=avg_log2FC)
  pdf(paste0(work_dir,'DE/de-heatmap.pdf'),width=12,height=12)
  DoHeatmap(object=Seu,features = top10$gene)+NoLegend()
  dev.off()
  ###########vioplot############################################################
  pdf(paste0(work_dir,'/DE/','de-vioplot.pdf'),width=9,height=9)
  VlnPlot(object=Seu,features = top10$gene[seq(1,81,10)])
  dev.off()
  #########dotplot##########################################################
  pdf(paste0(work_dir,'/DE/','de-dotplot.pdf'),width=9,height=9)
  DotPlot(object = Seu,features = top10$gene[seq(1,81,10)])
  dev.off()
  ############scatterplot###################################################
  pdf(paste0(workdir,'/DE/','de-scatterplot.pdf'),width=9,height = 9)
  FeaturePlot(object=Seu,features = top10$gene[seq(1,81,10)])
  dev.off()
  
  
  saveRDS(Seu,file=paste0(work_dir,'/DE/','Seurat_Seu.rds'))
  
  
}