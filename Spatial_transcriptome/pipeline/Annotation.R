

Annotation = function(Seu, method = "singleR",
                      singler_Ref = NULL , scibet_Ref = NULL ,manual_Ref = NULL,
                      work_dir,save_figure_dir){
  ## method parameter Available options are:
  ## default: singleR [paper] 
  ## scibet [paper]
  ##
  if(method == "singleR"){
    stopifnot(!is.null(singler_Ref))
    print('==========Annoataion using singler, start!==========================================')
    suppressMessages(library(SingleR))
    
    
    
    pred.Seu=SingleR(test=Seu@assays$Spatial@data,ref=singler_Ref,
                     labels=singler_Ref$label.main,clusters=Seu@active.ident,
                     fine.tune = T)
    celltype=data.frame(clusterID=levels(Seu@meta.data$seurat_clusters),
                        SingleRID=pred.Seu$labels)
    
    dir.create(paste0(work_dir,'/singler'),showWarnings = F,recursive = T)
    write.table(celltype,file=paste0(work_dir,"/singler/celltype.csv"),sep=',')
    
    singlerpred=Seu@meta.data$seurat_clusters
    levels(singlerpred)=pred.Seu$labels
    Seu@meta.data$singler=singlerpred
    
    write.table(Seu@meta.data,file=paste0(work_dir,'/singler/annotation_by_singler.csv'),sep=',')
    
    pic1=DimPlot(Seu,group.by='singler')
    pic2=SpatialDimPlot(Seu,group.by='singler')
    
    
    ggsave(pic1,filename = paste0(save_figure_dir,'/step4_singler_umap.pdf'),width=6,height=4)
    
    ggsave(pic2,filename = paste0(save_figure_dir,'/step4_singler_spatialplot.pdf'),width=4,height=4)
    
    #save(Seu,file=paste0(work_dir,'/Seurat_Seu.rds'))
    
    print('==========Annotation, Done!==========================================')
    return(Seu)
    
  }else if(method == "scibet"){
    stopifnot(!is.null(scibet_Ref))
    ## scibet must give path about the core model, like work_dir+'/GSE109774_scibet_core.csv'
    print('==========Annoataion using scibet, start!==========================================')
    
    dir.create(paste0(work_dir,'/scibet'),showWarnings = F,recursive = T)
    
    suppressMessages(library(tidyverse))
    suppressMessages(library(scibet))
    
    #model=read.csv(paste0(work_dir,'/GSE109774_scibet_core.csv'))
    model=read.csv(scibet_Ref)
    model=pro.core(model)
    query=t(as.matrix(Seu@assays$Spatial@counts))
    prd=LoadModel(model)
    label= prd(query)
    
    Seu@meta.data$scibet=factor(label)
    
    write.table(Seu@meta.data,file=paste0(work_dir,'/scibet/annotation_by_scibet.csv'),sep=',')
    save(Seu,file=paste0(work_dir,'/scibet/Seurat_Seu_scibet.rds'))
    
    ###########pic###################################################
    p1=SpatialDimPlot(object=Seu,group.by = 'scibet')
    p2=DimPlot(Seu,group.by='scibet')
    
    
    ggsave(p1,filename = paste0(save_figure_dir,'/step4_scibet_spatialplot.pdf'),width=4,height=4)
    
    ggsave(p2,filename = paste0(save_figure_dir,'/step4_scibet_umap.pdf'),width=8,height=4)
    
    #save(Seu,file=paste0(work_dir,'/Annot_seu.RData'))
    
    print('==========Annotation, Done!==========================================')
    return(Seu)
    
  }else if(method == "manual"){
    stopifnot(!is.null(manual_Ref))
    print('==========Manual annoataion, start!==========================================')
    #manual_ref = read.csv(manual_Ref)
    manual_ref = strsplit(manual_Ref, ",")[[1]]
    Seu@meta.data$manual=factor(Seu@meta.data$seurat_clusters,labels=manual_ref)
    #print(manual_ref[1:3,])
    
  #   if (!identical(levels(Seu@meta.data$seurat_clusters), levels(factor(manual_ref$seurat_clusters)))) {
  # 	stop("manual annotation clusters do not match seurat clusters")
  #   }
  #   Seu@meta.data$manual=factor(Seu@meta.data$seurat_clusters,labels=manual_ref$manual_annot)
   
    
    p1=SpatialDimPlot(object=Seu,group.by = 'manual')
    p2=DimPlot(Seu,group.by='manual')
    
    ggsave(p1,filename = paste0(save_figure_dir,'/step4_manual_spatialplot.pdf'),width=4,height=4)
    
    ggsave(p2,filename = paste0(save_figure_dir,'/step4_manual_umap.pdf'),width=4,height=4)
    
    #save(Seu,file=paste0(work_dir,'/Annot_seu.RData'))
    print('==========Manual annotation, Done!==========================================')
    return(Seu)
    
  }else{
    print("Please select one method correctly!, You can choose singleR or scibet.")
    
  }
}



