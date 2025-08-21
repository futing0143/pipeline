library(Seurat)
library(ggplot2)
library(dplyr)


DR_Clustering = function(Seu, PC_nums, cluster_method = 1,resolution,
                         work_dir,save_figure_dir){
  ## cluster_method parameter: Algorithm for modularity optimization
  ## 1 = original Louvain algorithm; 
  ## 2 = Louvain algorithm with multilevel refinement;
  ## 3 = SLM algorithm;
  ## 4 = Leiden algorithm. Leiden requires the leidenalg python.
  
  print('==========clustering, start!==========================================')
  
  #dir.create(path = sprintf("%s/%s",work_dir,save_figure_dir), showWarnings =F, recursive = T)
  Seu=RunPCA(object=Seu,assay = "SCT", verbose = FALSE)
  pdf(paste0(save_figure_dir,"/step2_pca-elbowplot.pdf"),width=4,height=4)
  print(ElbowPlot(Seu))
  dev.off()
  
  Seu= FindNeighbors(Seu,reduction = "pca",dims = 1:PC_nums)#####number of pcs
  Seu=FindClusters(Seu,verbose = FALSE,algorithm = cluster_method,resolution = resolution)
  Seu=RunUMAP(Seu,reduction = "pca", dims = 1:PC_nums)
  
  c1= DimPlot(Seu, reduction = "umap", label = TRUE)
  c2=SpatialDimPlot(Seu, label = F, label.size = 3,alpha = 1.5)
  c3=SpatialDimPlot(Seu, label=F)
  c4=SpatialDimPlot(Seu, cells.highlight = CellsByIdentities(object = Seu, idents = c(0,2,4,6,7,8)), 
                    facet.highlight = TRUE, ncol = 3)
  
  ggsave(c2,file=paste0(save_figure_dir,"/step2_Seurat_SNN.pdf"),width=4,height = 4)
  
  pdf(paste0(save_figure_dir,"/step2_sct_result_m.pdf"),width=8,height = 4)
  print(c1+c2)
  dev.off()
  
  ggsave(c4,file=paste0(save_figure_dir,'/step2_sct_result_highlight.pdf'),width=6,height=6)
  #save(Seu,file=paste0(work_dir,'/clustering_seuratobj.Rdata'))
  levels_str <- paste(as.numeric(levels(Seu@meta.data$seurat_clusters)), collapse = ",")
  writeLines(levels_str, paste0( work_dir,"/nums.csv"))

  print('clustering, done! Clustering result is stored in your work directory!')
  return(Seu)
  
}