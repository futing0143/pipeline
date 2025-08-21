#终端输入R，进入R环境
R
#载入需要的程辑包
library(velocyto.R)
library(Seurat)
#需要dectools包安装github上的包
install.packages("devtools")
library(devtools)
#安装velocyto.R包，或者去官网下载通过devtools_install本地安装
install_github("velocyto-team/velocyto.R")
  
#读取loom文件

#/home/Zheng_team/jyyang/V1_Mouse_Brain_Sagittal_Posterior_Section_1/outs/velocyto
adata<-read.loom.matrices("/home/Zheng_team/jyyang/V1_Mouse_Brain_Sagittal_Posterior_Section_1/outs/velocyto/possorted_genome_bam_Q74RP.loom")
#读取已经聚类分群过的seurat对象
load("/home/Zheng_team/jyyang/V1_Mouse_Brain_Sagittal_Posterior_Section_1/outs/velocyto/Trajectory_Inference_seuratobj.Rdata")


#注意：这里第二个参数是Seurat对象的行名字的尾巴（上面图片）
colnames(adata$spliced)<-paste0(colnames(adata$spliced),"-1")
#注意：这里第一个参数是loom的列名字的前面字符串（上面图片）
colnames(adata$spliced)<-gsub("possorted_genome_bam_Q74RP:","",colnames(adata$spliced))
colnames(adata$unspliced)<-colnames(adata$spliced)
colnames(adata$ambiguous)<-colnames(adata$spliced)

for (i in rownames(seu@meta.data)) {
 print(which(i==colnames(adata$spliced)) )
}

# 由于Seurat的对象筛选了数据，所以两个文件细胞并不相同，以Seurat对象为准
adata$spliced<- adata$spliced[,rownames(seu@meta.data)]
adata$unspliced<-adata$unspliced[,rownames(seu@meta.data)]
adata$ambiguous<-adata$ambiguous[,rownames(seu@meta.data)]
sp<-adata$spliced
unsp<-adata$unspliced
umap<-seu@reductions$umap@cell.embeddings
# 估计细胞的距离
cell.dist <- as.dist(1-armaCor(t(seu@reductions$umap@cell.embeddings)))
fit.quantile <- 0.02
rvel.cd <- gene.relative.velocity.estimates(sp,unsp,deltaT=2,kCells=10, cell.dist=cell.dist,fit.quantile=fit.quantile,n.cores=24)
#calculating cell knn ... done
#calculating convolved matrices ... done
#fitting gamma coefficients ... done. succesfful fit for 20405 genes
#filtered out 14436 out of 20405 genes due to low nmat-emat correlation
#filtered out 774 out of 5969 genes due to low nmat-emat slope
#calculating RNA velocity shift ... done
#calculating extrapolated cell state ... done
library(ggplot2)
gg <- UMAPPlot(seu)
ggsave(gg,paste0(work_dir,"RNA_velocity/UMAP.pdf"),width = 5, height =5 )
pdf("/home/Zheng_team/jyyang/V1_Mouse_Brain_Sagittal_Posterior_Section_1/outs/velocyto/cell_velocity.pdf",height=6,width=8)
colors <- as.list(ggplot_build(gg)$data[[1]]$colour)
names(colors) <- rownames(umap)
p1 <- show.velocity.on.embedding.cor(umap,rvel.cd,n=30,scale='sqrt',cell.colors=ac(colors,alpha=0.5),cex=0.8,arrow.scale=2,show.grid.flow=T,min.grid.cell.mass=1.0,grid.n=50,arrow.lwd=1,do.par=F,cell.border.alpha =0.1,USE_OPENMP=1,n.cores=24,main="Cell Velocity")
print(p1)
dev.off()

