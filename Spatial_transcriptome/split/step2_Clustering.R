#!/usr/bin/env Rscript
rm(list = ls())
library(argparse)
source("/home/Zheng_team/jyyang/ST_pipeline/pipeline/SourceFunction.R")


parser=ArgumentParser(description='script for preprocessing ST data')
parser$add_argument('-d','--datadir',dest='datadir',help='input ST data path')
parser$add_argument('-p','--pcnum',default=50,type='integer',
                    help='Dimensions of reduction to use as input when we use "PCA" to reduce dimension')
parser$add_argument('-c','--cluster',default=1,type='integer',
                    help='cluster_method parameter: Algorithm for modularity optimization
 1 = original Louvain algorithm [default]; 
 2 = Louvain algorithm with multilevel refinement;
 3 = SLM algorithm;
 4 = Leiden algorithm. Leiden requires the leidenalg python.')
parser$add_argument('-r','--resolution',default=0.8,type='numeric',
                    help=' Value of the resolution parameter, 
                    use a value above (below) 1.0 if you want to obtain a larger (smaller) number of communities.')
parser$add_argument('-o','--output',help='save your figures')

opts = parser$parse_args()



if(length(which(list.files(opts$datadir)=="preprocess_seu.RData"))==0){
  print("please run the data preprocessing first !")
}else{
  load(paste0(opts$datadir,"/preprocess_seu.RData"))
  ## Dimension Reduction and Clustering
  seu=DR_Clustering(Seu=seu, PC_nums=opts$pcnum, cluster_method = opts$cluster,
                    resolution=opts$resolution,
                    work_dir=opts$datadir,
                    save_figure_dir=opts$output)
}
save(seu, file = paste0(opts$datadir,"/DR_seu.RData"))


