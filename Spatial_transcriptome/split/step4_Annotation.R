#!/usr/bin/env Rscript
rm(list = ls())
library(argparse)
source("/home/Zheng_team/jyyang/ST_pipeline/pipeline/SourceFunction.R")

parser=ArgumentParser(description='script for annotating ST data')
parser$add_argument('-d','--datadir',dest='datadir',help='input ST data path')
parser$add_argument('-s','--specie',default="Mouse",type='character',
                    help='specific the specie of your sample')
parser$add_argument('-m','--method',default="scibet",type='character',
                    help=' specific the method for annoation. Here are some optional parameters:
                          singleR, scibet, manual
                        ')
parser$add_argument('-l','--annotlist',default=NULL,type='character',
                    help='if you specific the manual annotation method, you must input the
                         annoation list')
parser$add_argument('-o','--output',help='save your figures')

opts = parser$parse_args()




if(length(which(list.files(opts$datadir)=="DE_seu.RData"))==0){
  print("please run the DEG analysis first !")
}else{
  load(paste0(opts$datadir,"/DE_seu.RData"))
  if(opts$method == "singleR"){
    if(opts$specie == "Mouse"){
      library(celldex)
      load("/home/Zheng_team/jyyang/ST_pipeline/singler/MouseRNAseqData.RData")
      #Ref = celldex::MouseRNAseqData()
      seu = Annotation(Seu=seu, method = "singleR",
                       singler_Ref = Ref, scibet_Ref = NULL,manual_Ref = NULL,
                       work_dir=opts$datadir,save_figure_dir = opts$output)
    }
    if(opts$specie == "Human"){
      library(celldex)
      load("/home/Zheng_team/jyyang/ST_pipeline/singler/HumanPrimaryCellAtlasData.RData")
      #Ref = celldex::HumanPrimaryCellAtlasData()
      seu = Annotation(Seu=seu, method = "singleR",
                       singler_Ref = Ref, scibet_Ref = NULL,manual_Ref = NULL,
                       work_dir=opts$datadir,save_figure_dir = opts$output)
    }
    save(seu,file=paste0(opts$datadir,"/Annot_seu.RData"))
  }
  if(opts$method == "scibet"){
    if(opts$specie == "Mouse"){
      
      seu = Annotation(Seu=seu, method = "scibet",
                       singler_Ref = NULL, 
                       scibet_Ref = "/home/Zheng_team/jyyang/ST_pipeline/scibet/GSE109774_scibet_core.csv",
                       work_dir=opts$datadir,save_figure_dir = opts$output)
    }
    if(opts$specie == "Human"){
      
      seu = Annotation(Seu=seu, method = "scibet",
                       singler_Ref = NULL, scibet_Ref = "/home/Zheng_team/jyyang/ST_pipeline/scibet/major_human_cell_types.csv",manual_Ref = NULL,
                       work_dir=opts$datadir,save_figure_dir = opts$output)
    }
    save(seu,file=paste0(opts$datadir,"/Annot_seu.RData"))
  }
  if(opts$method == "manual"){
    seu = Annotation(Seu=seu, method = "manual",
                     singler_Ref = NULL, scibet_Ref = NULL,manual_Ref = opts$annotlist,
                     work_dir=opts$datadir,save_figure_dir = opts$output)
    save(seu,file=paste0(opts$datadir,"/Annot_seu.RData"))
  }
  
  #save(seu,file=paste0(opts$datadir,"/Annot_seu.RData"))
  
}

