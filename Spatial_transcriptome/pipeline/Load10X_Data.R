library(Seurat)

Load10X_Data = function(data.dir){
#  if (spaceranger.version == "2.0") {
#    ## change the tissue_positions.csv, so that Load10X_spatial can load successfully.
#    tissue.positions <- read.csv(file = file.path(paste0(data.dir,"/spatial/","tissue_positions.csv")), 
#                                 header = F, as.is = TRUE, row.names = 1,skip = 1)
#    write.table(tissue.positions,file.path(paste0(data.dir,"/spatial/","tissue_positions_list.csv")),col.names=F,row.names=T,sep = ",") 
#    
#    seu=Load10X_Spatial(data.dir = data.dir)
#    
#  }else if(grepl('^1',spaceranger.version)){
#    seu=Load10X_Spatial(data.dir = data.dir)
#  }
  seu=Load10X_Spatial(data.dir = data.dir)
  return(seu)
  
}