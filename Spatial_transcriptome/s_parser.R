#!/usr/bin/env Rscript
library(argparse)
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(hdf5r)
library(ggpubr)
###############20221110#########################################
parser=ArgumentParser(description='script for loading ST data')
parser$add_argument('-d','--datadir',dest='datadir',help='input ST data path')
parser$add_argument('-f','--',dest='filename',help='input ST h5 filename')
parser$add_argument('-P','--PCs',default=50, type='integer',help='choose number of Pcs',)
parser$add_argument('-r','--resolution',dest='resolution on louvain',
                    help='key on Louvain clustering',default=0.8)
parser$add_argument('-a','--annotation',default='scibet',type='character',
                    dest='annotation tool',help='choose the method of annotation')
parser$add_argument('-l','--logfc',default=0.5,type='numeric',dest='the log foldchage',
                    help='the paramer of DE analysis')
parser$add_argument('-p','--pvalue',default=.05,type='numeric',dest='the adjusted pvalues',
                    help='the paramer of De analysis')
opts = parser$parse_args()
seu=Load10X_Spatial(data.dir = opts$datadir, filename=opts$filename)
print('==========load 10X visium,done!=================================')
print(seu)
dir.create(paste0(opts$datadir,'/visual'))
my_visual=paste0(opts$datadir,'/visual')
my_workdir=opts$datadir
########Data preprocessing##################
print('==============data processing,start!============================')
plot1=VlnPlot(seu, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2=SpatialFeaturePlot(seu, features = "nCount_Spatial") + theme(legend.position = "right")
pdf(file=paste0(my_visual,'/visual/seurat_vioplot.pdf'),width=8,height = 4)
wrap_plots(plot1, plot2)
dev.off()
######################SCT#############################################
source('clustering.R')
seu=DataPreprocess(seu)
print(seu)
print('SCT,done!')
#####################clustering########################################
print('==========clustering,start!==========================================')
seu=DR_Clustering(Seu=seu, PC_nums=opts$PCs, cluster_method = 1,resolution=opts$r,
                           work_dir=my_workdir,save_figure_dir=my_visual)
print('clustering,done!')
####################annotation#########################################
print('============annotation,start!========================================')
seu=Annotation(Seu=seu,method=opts$annotation,work_dir=opts$datadir)
print('annotation,done!')
####################DE analysis#######################################
print('=============DE analysis,start!=========================================')
DEanalysis(object=seu,logFC=opts$logfc, adjPvalue=opts$pvalue,min.pct = 0.25, 
           work_dir=my_workdir)
print('=============DE analysis,done!==========================================')
