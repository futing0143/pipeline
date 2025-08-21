#!/usr/bin/env Rscript
rm(list = ls())
library(argparse)
source("/home/Zheng_team/jyyang/ST_pipeline/pipeline/SourceFunction.R")


parser=ArgumentParser(description='script for DEG analysis')
parser$add_argument('-d','--datadir',dest='datadir',help='input ST data path')
parser$add_argument('-l','--logfc',default=0.5,type='numeric',
                    help='Limit testing to genes which show, on average, at least X-fold difference (log-scale) between the two groups of cells.')
parser$add_argument('-m','--minpct',default=0.25,type='numeric',
                    help='only test genes that are detected in a minimum fraction of min.pct cells in either of the two populations. 
                          Meant to speed up the function by not testing genes that are very infrequently expressed.')
parser$add_argument('-p','--adjpvalue',default=0.05,type='numeric',
                    help=' the threshold of adjpvalue ')
parser$add_argument('-o','--output',help='save your figures')

opts = parser$parse_args()




if(length(which(list.files(opts$datadir)=="DR_seu.RData"))==0){
  print("please run the dimension reduction first !")
}else{
  load(paste0(opts$datadir,"/DR_seu.RData"))
  ## DE analysis
  seu = DE_analysis(Seu=seu,logFC=opts$logfc, min.pct = opts$minpct, 
                    adjPvalue=opts$adjpvalue,
                    work_dir=opts$datadir,save_figure_dir = opts$output)
}
save(seu,file=paste0(opts$datadir,"/DE_seu.RData"))


