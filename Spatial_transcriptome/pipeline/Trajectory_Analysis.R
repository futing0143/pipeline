
library(Matrix)
library(monocle)
library(Seurat)

Trajectory_Inference = function(Seu, work_dir, idents,marker ){
  
  print('==========Trajectory analysis, start!==========================================')
  dir.create(paste0(work_dir,'/Trajectory'),showWarnings = F,recursive = T)
  Mono_tj=subset(Seu, idents= idents)
  Mono_mat=as.matrix(Mono_tj@assays$SCT@counts)
  feature_ann=data.frame(gene_id=rownames(Mono_mat))
  rownames(feature_ann)=rownames(Mono_mat)
  Mono_fd=new("AnnotatedDataFrame", data = feature_ann)
  sample_ann=Mono_tj@meta.data
  rownames(sample_ann)=colnames(Mono_mat)
  Mono_pd=new("AnnotatedDataFrame", data =sample_ann)
  
  #build new cell data set
  Mono.cds=newCellDataSet(Mono_mat,phenoData =Mono_pd,featureData =Mono_fd,
                          expressionFamily=negbinomial.size())
  
  #check phenodataˇ˘featuredata
  head(pData(Mono.cds))
  head(fData(Mono.cds))
  Mono.cds =estimateSizeFactors(Mono.cds)
  Mono.cds=estimateDispersions(Mono.cds)
  disp_table=dispersionTable(Mono.cds)
  unsup_clustering_genes=subset(disp_table, mean_expression >= 0.1)
  Mono.cds =setOrderingFilter(Mono.cds, unsup_clustering_genes$gene_id)
  #DDRtree
  Mono.cds =reduceDimension(Mono.cds,max_components = 2,method = 'DDRTree')
  #psudotime value
  Mono.cds =orderCells(Mono.cds)
  write.table(pData(Mono.cds),sep=',',file = paste0(work_dir,'/Trajectory',"/monocle_stat.csv"))
  
  ##############visual###########################
  
  p1=plot_cell_trajectory(Mono.cds,cell_size = 1,color_by='State')
  ggsave(p1,file = paste0(work_dir,'/Trajectory','/trajectory1.pdf'),width=4,height=4)
  
  p2=plot_cell_trajectory(Mono.cds, color_by = "seurat_clusters",cell_size = 1)
  ggsave(p2,file= paste0(work_dir,'/Trajectory','/mo1.pdf'),width=4,height=4)
  
  p3=plot_cell_trajectory(Mono.cds, color_by = "Pseudotime")
  ggsave(p3,file= paste0(work_dir,'/Trajectory','/trajectory3.pdf'), width=4,height = 4)
  
  p4=plot_cell_trajectory(Mono.cds,markers = marker)
  ggsave(p4,file= paste0(work_dir,'/Trajectory','/trajectory4.pdf'), width=4,height = 4)
  
  print('==========Trajectory analysis, done!==========================================')
  return(Seu)
  
}

