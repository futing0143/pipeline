
library(Seurat)
suppressMessages(library(patchwork))

DataPreprocess = function(Seu, method = "SCT",
                          variable.features.n = 3000,
                          variable.features.rv.th = 1.3,
                          save_figure_dir){
  print('==============data processing,start!============================')
  dir.create(save_figure_dir,showWarnings = F,recursive = T)
  plot1=VlnPlot(Seu, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
  plot2=SpatialFeaturePlot(Seu, features = "nCount_Spatial") + theme(legend.position = "right")
  pdf(file=paste0(save_figure_dir,'/step1_seurat_vioplot.pdf'),width=8,height = 4)
  print(wrap_plots(plot1, plot2))
  dev.off()
  Seu=SCTransform(Seu,assay = "Spatial", verbose = FALSE,variable.features.n = 3000,
                  variable.features.rv.th = 1.3)
  
  print('SCT,done!')
  return(Seu)
}
