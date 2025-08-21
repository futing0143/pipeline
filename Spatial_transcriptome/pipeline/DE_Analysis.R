DE_analysis = function(Seu, logFC, adjPvalue,min.pct = 0.25, 
                       work_dir, save_figure_dir){
  print('==========DE analysis, start!==========================================')
  dir.create(paste0(work_dir,'/DE'),showWarnings = F,recursive = T)
  Seu.markers=FindAllMarkers(object = Seu,only.pos = FALSE, min.pct = min.pct,
                             logfc.threshold = logFC)
  DE_markers=Seu.markers[(abs(as.numeric(as.vector(Seu.markers$avg_log2FC)))>logFC &
                            as.numeric(as.vector(Seu.markers$p_val_adj))<adjPvalue),]
  
  write.table(DE_markers,file=paste0(work_dir,'/DE/','DE_marker.csv'),sep=',',row.names=F,quote=F)
  
  top10 = Seu.markers %>% group_by(cluster) %>% top_n(n=10,wt=avg_log2FC)
 
  ########### Heatmap ########################################################
  figure1 = DoHeatmap(object = Seu,features = top10$gene)+NoLegend()
  ggsave(figure1,filename =paste0(save_figure_dir,'/step3_de-heatmap.pdf'),width=12,height=12)
 
  ########### vioplot ########################################################
 # pdf(paste0(save_figure_dir,'/step3_de-vioplot.pdf'),width=9,height=9)
  figure2 = VlnPlot(object=Seu,features = top10$gene[seq(1,81,10)])
  ggsave(figure2,filename =paste0(save_figure_dir,'/step3_de-vioplot.pdf'),width=9,height=9)
  
 # dev.off()
  
  ######### dotplot ##########################################################
 # pdf(paste0(save_figure_dir,'/step3_de-dotplot.pdf'),width=9,height=9)
  figure3 = DotPlot(object = Seu,features = top10$gene[seq(1,81,10)])
  ggsave(figure3,filename =paste0(save_figure_dir,'/step3_de-dotplot.pdf'),width=9,height=9)
  
 # dev.off()
  ############ scatterplot ###################################################
 # pdf(paste0(workdir,'/DE/','step3_de-scatterplot.pdf'),width=9,height = 9)
  figure4 = FeaturePlot(object = Seu,features = top10$gene[seq(1,81,10)])
  ggsave(figure4,filename =paste0(save_figure_dir,'/step3_de-scatterplot.pdf'),width=9,height=9)
  
 # dev.off()
  
  
  saveRDS(Seu,file=paste0(work_dir,'/DE/','Seurat_data.rds'))
  print('DE analysis, done! DE result is stored in your work directory!')
  return(Seu)
}