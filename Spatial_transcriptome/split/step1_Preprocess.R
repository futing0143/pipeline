#!/usr/bin/env Rscript
rm(list = ls())
library(argparse)
source("/home/Zheng_team/jyyang/ST_pipeline/pipeline/SourceFunction.R")

parser=ArgumentParser(description='script for loading ST data')
parser$add_argument('-d','--datadir',dest='datadir',help='input ST data path')
parser$add_argument('-f','--hvg',default=3000,type='integer',help='HVG num for SCT preprocessing')
parser$add_argument('-r','--rv',default=1.3,type='numeric',help='HVG rv for SCT preprocessing')
parser$add_argument('-o','--output',dest='output',help='save your figures')

opts = parser$parse_args()

seu=Load10X_Data(data.dir = opts$datadir)
seu=DataPreprocess(Seu=seu,
                   variable.features.n = opts$hvg,
                   variable.features.rv.th = opts$rv, 
                   save_figure_dir = opts$output
                  )
save(seu,file = paste0(opts$datadir,"/preprocess_seu.RData"))

