library(argparse)
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(CellChat)
library(patchwork)
library(NMF)
library(ggalluvial)
load("/home/Zheng_team/jyyang/V1_Mouse_Brain_Sagittal_Posterior_Section_1/outs/velocyto/Trajectory_Inference_seuratobj.Rdata")

datadir = "D:/Test/Mouse/"
#filename = "filtered_feature_bc_matrix.h5"
dir.create(paste0(datadir,'/visual'))
my_visual=paste0(datadir,'/visual/')
my_workdir=datadir
load("D:/Test/Mouse/clustering_seuratobj.RData")
work_dir = my_workdir

options(stringsAsFactors = FALSE)
Run_Cellchat = function(Seu, work_dir,CellChatDB = CellChatDB.mouse){
  print('==========Cellchat, start!==========================================')
  dir.create(paste0(work_dir,'/Cellchat'),showWarnings = F,recursive = T)
  data.input=Seu@assays$SCT@data
  labels=Seu@meta.data[,c('seurat_clusters','singler','scibet')]
  
  meta=labels # create a dataframe of the cell labelsD
  cellchat=createCellChat(object = data.input,meta=meta,group.by = 'scibet')
  cellchat=addMeta(cellchat, meta = meta)
  cellchat=setIdent(cellchat, ident.use = "scibet") # set "labels" as default cell identity
  #levels(cellchat@idents) # show factor levels of the cell labels
  groupSize = as.numeric(table(cellchat@idents)) # number of cells in each cell group
  
  #############part 2:分析配受体通讯概率#######################################
  ########################整合配体受体交互数据库#######################
  
  #CellChatDB=CellChatDB.mouse # use CellChatDB.mouse if running on mouse data
  pdf(paste0(work_dir,'/Cellchat','/CellchatDB_mouse.pdf'),width=9,height = 4)
  showDatabaseCategory(CellChatDB)
  dev.off()
  
  # Show the structure of the database
  dplyr::glimpse(CellChatDB$interaction)
  # use a subset of CellChatDB for cell-cell communication analysis
  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
  CellChatDB.use
  # use Secreted Signaling
  # use all CellChatDB for cell-cell communication analysis
  # CellChatDB.use <- CellChatDB # simply use the default CellChatDB
  
  # Show the structure of the database
  dplyr::glimpse(CellChatDB$interaction)
  cellchat@DB <- CellChatDB.use
  ##预处理用于细胞通信分析的表达数据
  cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
  #dim(cellchat@data.signaling)
  
  ############分析通讯概率######################
  ###(1)首先鉴别每个细胞群的高表达(logFC>0)的配受体对基因（差异分析）
  cellchat@var.features %>% dim() #NULL
  cellchat <- identifyOverExpressedGenes(cellchat)
  # cellchat@var.features$features.info %>% head(2)
  # table(cellchat@var.features$features.info$clusters)
  ###(2)然后将这些高表达配受体基因关联的通路整理到LR对象里
  cellchat@LR #list()
  cellchat <- identifyOverExpressedInteractions(cellchat)
  #head(cellchat@LR$LRsig, 1) %>% t()
  ###(3) (optinal)再然后根据PPI网络对data.signaling表达矩阵进行diffusion process处理，主要是避免过度的稀疏性
  ### useful when analyzing single-cell data with shallow sequencing depth 
  ### because the projection reduces the dropout effects of signaling genes, 
  ### in particular for possible zero expression of subunits of ligands/receptors
  #cellchat@data.project %>% dim() 
  cellchat <- projectData(cellchat, PPI.human)
  #cellchat@data.project %>% dim() 
  #cellchat
  ###(4)之后就可以计算配受体通讯概率
  #cellchat@net 
  cellchat <- computeCommunProb(cellchat)
  # cellchat@net$prob %>% dim()
  # cellchat@net$prob[1:4,1:4,1]
  # cellchat@net$pval[1:4,1:4,1]
  
  #########基于配受体通讯的衍生分析1###########################
  ###(1)归纳细胞群之间的通讯
  cellchat <- aggregateNet(cellchat)
  ##有如下两类结果 count,weight
  # cellchat@net$count %>% dim()
  # cellchat@net$count[1:4,1:4]
  ##summarizing the communication probability.
  # cellchat@net$weight %>% dim()
  # cellchat@net$weight[1:4,1:4]
  #(2) 将配受体水平的细胞通讯归纳为通路水平的细胞通讯
  ###summarizing all related ligands/receptors
  #cellchat@netP #list()
  cellchat <- computeCommunProbPathway(cellchat)
  #cellchat@netP$prob %>% dim()
  tmp = cellchat@netP$prob
  #dimnames(tmp)
  netP_df = lapply(dimnames(tmp)[[3]], function(x){
    # x=dimnames(a)[[3]][1]
    tmp[,,x] %>% as.data.frame() %>%
      tibble::rownames_to_column("Source") %>%
      dplyr::mutate(Pathway=x) %>%
      dplyr::select(Pathway, Source, dplyr::everything())
    
  }) %>% do.call(rbind, .)
  
  #查看感兴趣的细胞类型的涉及通路
  celltype=c("astrocyte", "Bergmann glial cell")
  idx1 = netP_df$Source %in% celltype
  idx2 = rowSums(netP_df[,c(-1,-2)])!=0
  idx3 = rowSums(netP_df[,celltype,drop=F])!=0
  netP_df[idx1 & idx2 | idx3, ]
  
  #################分析结果可视化############################################
  ##细胞群水平###############################################################
  groupSize <- as.numeric(table(cellchat@idents))
  #如下线link的宽度与细胞群之间存在通讯配受体对数目成正比
  pdf(width = 4, height = 4, file =paste0(work_dir,'/Cellchat','/cell_net.pdf'))
  p1=netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                      label.edge= F, title.name = "Number of interactions")
  print(p1)
  dev.off()
  #也可以设置为与通讯配受体对概率和成正比
  #netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
  #                 label.edge= F, title.name = "Interaction weights/strength")
  
  #如果只想关注某一类细胞群相关的通讯情况
  mat <- cellchat@net$weight
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  #head(mat2)
  mat2["brain pericyte", ] <- mat["brain pericyte", ]
  pdf(width = 4, height = 4, file = paste0(work_dir,'/Cellchat', '/cell_net_celltype.pdf'))
  p2=netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                      edge.weight.max = max(mat), title.name = "brain pericyte")
  print(p2)
  dev.off()
  ##############################通路水平###########################################
  #(1)netVisual_aggregate()函数支持3种可视化布局，通过设置layout参数
  pathways.show <- c("CXCL") 
  vertex.receiver = seq(1,3)  
  pdf(width = 12, height = 8, file =paste0(work_dir,'/Cellchat/', pathways.show[1],'_cell_net_pathway.pdf'))
  p3=netVisual_aggregate(cellchat, signaling = pathways.show,  
                         vertex.receiver = vertex.receiver,
                         layout = "hierarchy")
  print(p3)
  dev.off()
  
  ############配受体对水平
  ## (1)通路与对应的配受体对
  
  pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, 
                                   geneLR.return = FALSE)
  
  pairLR.CXCL
  ## 可视化在通路的通讯水平中，哪些配受体的作用最大
  pdf(width = 8, height = 6, file = paste0(work_dir,'/Cellchat','/cell_peishouti.pdf'))
  p4 = netAnalysis_contribution(cellchat, signaling = pathways.show)
  print(p4)
  dev.off()
  ## (2)netVisual_individual()
  LR.show <- 'CXCL10_ACKR1'
  vertex.receiver = seq(1,2) # a numeric vector. 

  pdf(file = paste0(work_dir,'/Cellchat', '/cell_peishouti2.pdf'), 
      width = 10, height = 8)
  p5 = netVisual_individual(cellchat, signaling = pathways.show, 
                            pairLR.use = LR.show, 
                            vertex.receiver = vertex.receiver,
                            layout = "chord")
  print(p5)
  dev.off()
  ## (3)netVisual_bubble()气泡图
  ##有点类似的Seurat的dotplot()
  pdf(file =paste0(work_dir,'/Cellchat','/cell_peishouti2_dotplot.pdf'), 
      width = 10, height = 10)
  p6 = netVisual_bubble(cellchat, sources.use = 4, targets.use = c(5:11), 
                        remove.isolate = FALSE)
  print(p6)
  dev.off()
  # #指定通路所包含的配受体
  # pairLR.use <- extractEnrichedLR(cellchat, signaling = c("CCL","CXCL","FGF"))
  # netVisual_bubble(cellchat, sources.use = c(3,4), targets.use = c(5:8), 
  #                  pairLR.use = pairLR.use, remove.isolate = TRUE)
  
  
  
  
  
  ###########基于配受体通讯的衍生分析2
  ##鉴别senders, receivers等
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  cellchat@netP$centr %>% names()
  #(1)概括图
  pdf(file = paste0(result_dir, '/cell_peishouti2_summary.pdf'), 
      width = 6, height = 4)
  p7 =netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, 
                                        width = 8, height = 2.5, font.size = 8)
  print(p7)
  dev.off()
  #(2)重点可视化senders, receivers的关系
  ##all signaling pathways
  pdf(file=paste0(result_dir, '/cellchat_signaling_pathways.pdf'),
      width = 10, height = 8)
  p8 = netAnalysis_signalingRole_scatter(cellchat)
  print(p8)
  dev.off()
  ##也可以指定通路
  ## netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL"))
  #(3)所有通路在所有细胞群的出入度可视化
  ## which signals contributing most to outgoing  signaling of certain cell groups.
  pdf(file=paste0(result_dir, '/cellchat_signaling_heatmap.pdf'),
      width = 10, height = 8)
  p9 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
  print(p9)
  dev.off()
  # ## which signals contributing most to incoming signaling of certain cell groups.
  # netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
  #######NMF detects patterns

  selectK(cellchat, pattern = "outgoing") #time consuming
  #根据上述结果，提示可能有3个潜在的Pattern
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing",
                                            k = 3)
  
  #桑基图
  pdf(file=paste0(result_dir, '/cellchat_signaling_pattern.pdf'))
  p10 = netAnalysis_river(cellchat, pattern = "outgoing")
  print(p10)
  dev.off()
  
}
##################begin cellchat########################################
###################part 1: creat cellchat object########################
my_workdir= opts$dir
#load(opts$file)
#data = readRDS(opts$file)
#my_workdir = 'C:/Users/31207/BGI/plant_sc/beijing/147_res/bin15/stlearn/'
#load(paste0(my_workdir, 'Seurat_data.RData'))
ls()
head(data@meta.data)
result_dir= file.path(my_workdir,'cellchat')
if (file.exists(result_dir)) { print('ok')} else { dir.create(result_dir)}
data=load(opts$file)
data.input=data@assays$SCT@data
labels=data@meta.data[,c('seurat_clusters','singler','scibet')]
meta=labels # create a dataframe of the cell labelsD
head(meta)
cellchat=createCellChat(object = data.input,meta=meta,group.by = 'scibet')
table(cellchat@idents)
cellchat=addMeta(cellchat, meta = meta)
cellchat=setIdent(cellchat, ident.use = "scibet") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
groupSize = as.numeric(table(cellchat@idents)) # number of cells in each cell group
groupSize


#############part 2:分析配受体通讯概率#######################################
########################整合配体受体交互数据库#######################
CellChatDB=CellChatDB.mouse # use CellChatDB.mouse if running on mouse data
pdf(paste0(result_dir,'/CellchatDB_mouse.pdf'),width=9,height = 4)
showDatabaseCategory(CellChatDB)
dev.off()
# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
CellChatDB.use
# use Secreted Signaling
# use all CellChatDB for cell-cell communication analysis
# CellChatDB.use <- CellChatDB # simply use the default CellChatDB

# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
cellchat@DB <- CellChatDB.use
##预处理用于细胞通信分析的表达数据
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
dim(cellchat@data.signaling)
############分析通讯概率######################
###(1)首先鉴别每个细胞群的高表达(logFC>0)的配受体对基因（差异分析）
cellchat@var.features %>% dim() #NULL
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat@var.features$features.info %>% head(2)
table(cellchat@var.features$features.info$clusters)
###(2)然后将这些高表达配受体基因关联的通路整理到LR对象里
cellchat@LR #list()
cellchat <- identifyOverExpressedInteractions(cellchat)
head(cellchat@LR$LRsig, 1) %>% t()
###(3) (optinal)再然后根据PPI网络对data.signaling表达矩阵进行diffusion process处理，主要是避免过度的稀疏性
### useful when analyzing single-cell data with shallow sequencing depth 
### because the projection reduces the dropout effects of signaling genes, 
### in particular for possible zero expression of subunits of ligands/receptors
cellchat@data.project %>% dim() 
cellchat <- projectData(cellchat, PPI.human)
cellchat@data.project %>% dim() 
cellchat
###(4)之后就可以计算配受体通讯概率
cellchat@net 
cellchat <- computeCommunProb(cellchat)
cellchat@net$prob %>% dim()
cellchat@net$prob[1:4,1:4,1]
cellchat@net$pval[1:4,1:4,1]
#########基于配受体通讯的衍生分析1###########################
###(1)归纳细胞群之间的通讯
cellchat <- aggregateNet(cellchat)
##有如下两类结果 count,weight
cellchat@net$count %>% dim()
cellchat@net$count[1:4,1:4]
##summarizing the communication probability.
cellchat@net$weight %>% dim()
cellchat@net$weight[1:4,1:4]
#(2) 将配受体水平的细胞通讯归纳为通路水平的细胞通讯
###summarizing all related ligands/receptors
cellchat@netP #list()
cellchat <- computeCommunProbPathway(cellchat)
cellchat@netP$prob %>% dim()
tmp = cellchat@netP$prob
dimnames(tmp)
netP_df = lapply(dimnames(tmp)[[3]], function(x){
  # x=dimnames(a)[[3]][1]
  tmp[,,x] %>% as.data.frame() %>%
    tibble::rownames_to_column("Source") %>%
    dplyr::mutate(Pathway=x) %>%
    dplyr::select(Pathway, Source, dplyr::everything())
  
}) %>% do.call(rbind, .)
#查看感兴趣的细胞类型的涉及通路
celltype=c("astrocyte", "Bergmann glial cell")
idx1 = netP_df$Source %in% celltype
idx2 = rowSums(netP_df[,c(-1,-2)])!=0
idx3 = rowSums(netP_df[,celltype,drop=F])!=0
netP_df[idx1 & idx2 | idx3, ]
#################分析结果可视化############################################
##细胞群水平###############################################################
groupSize <- as.numeric(table(cellchat@idents))
#如下线link的宽度与细胞群之间存在通讯配受体对数目成正比
pdf(width = 4, height = 4, file = paste0(result_dir, './cell_net.pdf'))
p1=netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                    label.edge= F, title.name = "Number of interactions")
print(p1)
dev.off()
#也可以设置为与通讯配受体对概率和成正比
#netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
#                 label.edge= F, title.name = "Interaction weights/strength")

#如果只想关注某一类细胞群相关的通讯情况
mat <- cellchat@net$weight
mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
head(mat2)
mat2["brain pericyte", ] <- mat["brain pericyte", ]
pdf(width = 4, height = 4, file = paste0(result_dir, './cell_net_celltype.pdf'))
p2=netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                    edge.weight.max = max(mat), title.name = "brain pericyte")
print(p2)
dev.off()
##############################通路水平###########################################
#(1)netVisual_aggregate()函数支持3种可视化布局，通过设置layout参数
pathways.show <- c("CXCL") 
vertex.receiver = seq(1,3)  
pdf(width = 12, height = 8, file = paste0(result_dir, './cell_net_pathway.pdf'))
p3=netVisual_aggregate(cellchat, signaling = pathways.show,  
                       vertex.receiver = vertex.receiver,
                       layout = "hierarchy")
print(p3)
dev.off()
# netVisual_aggregate(cellchat, signaling = pathways.show,  
#                     vertex.receiver = vertex.receiver,
#                     layout = "circle")
# netVisual_aggregate(cellchat, signaling = pathways.show, 
#                     vertex.receiver = vertex.receiver,
#                     layout = "chord")

##如果使用第3中和弦图的可视化方式，那么可以再进一步指定细胞高层次的分组
# group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4))
# names(group.cellType) <- levels(cellchat@idents)
# netVisual_chord_cell(cellchat, signaling = pathways.show, group = group.cellType, 
#                      title.name = paste0(pathways.show, " signaling network"))
############配受体对水平
## (1)通路与对应的配受体对

pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, 
                                 geneLR.return = FALSE)

pairLR.CXCL
## 可视化在通路的通讯水平中，哪些配受体的作用最大
pdf(width = 8, height = 6, file = paste0(result_dir, './cell_peishouti.pdf'))
p4 = netAnalysis_contribution(cellchat, signaling = pathways.show)
print(p4)
dev.off()
## (2)netVisual_individual()
LR.show <- 'CXCL10_ACKR1'
vertex.receiver = seq(1,2) # a numeric vector. 
# netVisual_individual(cellchat, signaling = pathways.show,  
#                     pairLR.use = LR.show, 
#                     vertex.receiver = vertex.receiver,
#                     layout = "hierarchy")
# netVisual_individual(cellchat, signaling = pathways.show,  
#                      pairLR.use = LR.show, 
#                      vertex.receiver = vertex.receiver,
#                      layout = "circle")
pdf(file = paste0(result_dir, '/cell_peishouti2.pdf'), 
    width = 10, height = 8)
p5 = netVisual_individual(cellchat, signaling = pathways.show, 
                          pairLR.use = LR.show, 
                          vertex.receiver = vertex.receiver,
                          layout = "chord")
print(p5)
dev.off()
## (3)netVisual_bubble()气泡图
##有点类似的Seurat的dotplot()
pdf(file = paste0(result_dir, '/cell_peishouti2_dotplot.pdf'), 
    width = 10, height = 10)
p6 = netVisual_bubble(cellchat, sources.use = 4, targets.use = c(5:11), 
                      remove.isolate = FALSE)
print(p6)
dev.off()
# #指定通路所包含的配受体
# pairLR.use <- extractEnrichedLR(cellchat, signaling = c("CCL","CXCL","FGF"))
# netVisual_bubble(cellchat, sources.use = c(3,4), targets.use = c(5:8), 
#                  pairLR.use = pairLR.use, remove.isolate = TRUE)





###########基于配受体通讯的衍生分析2
##鉴别senders, receivers等
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
cellchat@netP$centr %>% names()
#(1)概括图
pdf(file = paste0(result_dir, '/cell_peishouti2_summary.pdf'), 
    width = 6, height = 4)
p7 =netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, 
                                      width = 8, height = 2.5, font.size = 8)
print(p7)
dev.off()
#(2)重点可视化senders, receivers的关系
##all signaling pathways
pdf(file=paste0(result_dir, '/cellchat_signaling_pathways.pdf'),
    width = 10, height = 8)
p8 = netAnalysis_signalingRole_scatter(cellchat)
print(p8)
dev.off()
##也可以指定通路
## netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL", "CCL"))
#(3)所有通路在所有细胞群的出入度可视化
## which signals contributing most to outgoing  signaling of certain cell groups.
pdf(file=paste0(result_dir, '/cellchat_signaling_heatmap.pdf'),
    width = 10, height = 8)
p9 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
print(p9)
dev.off()
# ## which signals contributing most to incoming signaling of certain cell groups.
# netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
#######NMF detects patterns
library(NMF)
library(ggalluvial)
selectK(cellchat, pattern = "outgoing") #time consuming
#根据上述结果，提示可能有3个潜在的Pattern
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing",
                                          k = 3)

#桑基图
pdf(file=paste0(result_dir, '/cellchat_signaling_pattern.pdf'))
p10 = netAnalysis_river(cellchat, pattern = "outgoing")
print(p10)
dev.off()