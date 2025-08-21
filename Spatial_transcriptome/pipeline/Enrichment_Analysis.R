library(clusterProfiler) ## 4.2.2
library(org.Mm.eg.db)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(patchwork)
library(dplyr)
library(ggpubr)
library(aplot)
library(pathview)
library(RColorBrewer)
library(ggnewscale)

library(R.utils) ## For downloading KEGG data
R.utils::setOption("clusterProfiler.download.method",'auto')

Enrichment_Analysis = function( de_mat_path, method = "GO",cluster_num = 0,
                               ont_choose = "CC",KeyType = "ENTREZID", 
                               pvalue = 0.05,qvalue = 0.05,
                               minGSSize = 10, maxGSSize = 500, OrgDb = 'org.Mm.eg.db',
                               KEGG_organism = "hsa",
                               kegg_path_i = 1,kegg_path_j = 2,
                               work_dir,save_figure_dir){
  ## method parameter available options are:
  ## default: GO [paper]
  ## KEGG: [paper]
  if(file.exists(paste0(work_dir,'/GSEA'))){
    result_dir=paste0(work_dir,'/GSEA','/')
  }else{
    dir.create(paste0(work_dir,'/GSEA'),showWarnings = F,recursive = T)
    result_dir=paste0(work_dir,'/GSEA','/')
  }
  ## Attention ! You must run DE_Analysis
  de_mat=read.table(de_mat_path,sep=',',header=T)
  de_mat_c=de_mat[de_mat$cluster==cluster_num,]
  
  sprintf('shape of DEmat: %d, %d',dim(de_mat_c)[1],dim(de_mat_c)[2])
  gene_id=de_mat_c$gene
  ens_id=bitr(gene_id,fromType = 'SYMBOL',toType = c('ENSEMBL','ENTREZID'),
              OrgDb =  OrgDb,drop=F)
  de_mat_c1=de_mat_c[match(ens_id$SYMBOL,de_mat_c$gene),]
  de_mat_c2=cbind(de_mat_c1,ens_id)
  input=de_mat_c2[,c('avg_log2FC')]
  names(input)=de_mat_c2$ENTREZID
  gene=de_mat_c2[,c('ENTREZID')]
  
  if(method == "GO"){
    print('==========Enrichment Analysis using GO, start!===============================')
    print('====================load de_matrix===========================================')

    ######################GO classfication###############################################
    if(file.exists(paste0(result_dir,'GO_result'))){
      GO_result_dir=paste0(result_dir,'GO_result','/')
    }else{
      dir.create(paste0(result_dir,'GO_result'))
      GO_result_dir=paste0(result_dir,'GO_result','/')
    }
    ggo=groupGO(gene     = gene,
                OrgDb    = OrgDb,
                ont      = ont_choose,
                level    = 3,
                readable = TRUE,
                keyType = KeyType)
    
    write.table(ggo,sep=',',file=paste0(GO_result_dir,'GO_classification.csv'))
    
    ##GO over-representation analysis######################################
    ###Any gene ID type that is supported in OrgDb can be directly used in GO analyses.
    ###Users need to specify the keyType parameter to specify the input gene ID type.
    ego=enrichGO(gene  = gene, 
                 OrgDb = OrgDb,
                 ont = ont_choose,
                 pAdjustMethod = "BH",
                 keyType = KeyType,
                 pvalueCutoff  = pvalue,
                 qvalueCutoff  = qvalue,
                 readable      = TRUE)
    
    write.table(ego,sep=',',file=paste0(GO_result_dir,'enrichgo.csv'))
    
    pdf(paste0(save_figure_dir,'/Goplot.pdf'),width=10,height = 10)
    print(goplot(ego))
    dev.off()
    
    pdf(paste0(save_figure_dir,'/enrichgo_barplot.pdf'),width=8,height=8)
    print(barplot(ego,showCategory = 10)) 
    dev.off()
    
    pdf(paste0(save_figure_dir,'/enrichgo_dotplot.pdf'),width=8,height=8)
    print(dotplot(ego,showCategory=10))  
    dev.off()
    
    pdf(paste0(save_figure_dir,'/enrichgo_netplot.pdf'),width=10,height=10)
    print(cnetplot(ego)) 
    dev.off()
    
    
    ####################################################################
    ########################GSEA for GO
    ###########order#######################
    gsea_input=sort(input,decreasing = T)
    #######gsea GO##########################
    gsego=gseGO(geneList     = gsea_input,
                OrgDb        = OrgDb,
                ont          = ont_choose, 
                keyType      = KeyType,  
                minGSSize    = minGSSize, 
                maxGSSize    = maxGSSize, 
                pvalueCutoff = 1,
                verbose      = FALSE, 
                by           = "fgsea") 
    
    
    write.table(gsego,sep=',',file=paste0(GO_result_dir,'gsego_result.csv'))
   
    pdf(paste0(save_figure_dir,'/gseago_ridge.pdf'),width=6,height = 6)
    print(ridgeplot(gsego,5))
    dev.off()
    
    pdf(paste0(save_figure_dir,'/gseago_gsea.pdf'),width=6,height=6)
    print(gseaplot2(gsego,1:4))
    dev.off()
    
    ###############################new for ClusterProfiler 4.0
    
    edox=setReadable(ego, OrgDb, 'ENTREZID')
    edox2=pairwise_termsim(edox)
  
    t1=treeplot(edox2)
    t2=treeplot(edox2,cluster.params=list(method='average'))
    t3=aplot::plot_list(t1, t2, tag_levels='A')
    ggsave(t3, filename = paste0(save_figure_dir,'/go_treeplot.pdf'),width=10,height=10)
    
    ############################emaplot##########################
    p4=emapplot(edox2,layout.params=list(layout='circle'),
                cex.params=list(cex_category=0.5,category_label=0.5))
  
    ########layout=star', 'circle', 'gem', 'dh', 'graphopt', 'grid', 'mds', 
    ########       'randomly', 'fr', 'kk', 'drl' or 'lgl'. 
    ggsave(p4,filename = paste0(save_figure_dir,'/go_emaplot.pdf'),width=8,height =8)
    #######################################cir##############################
    ## convert gene ID to Symbol
    c3 <- cnetplot(edox, foldChange=input, circular = TRUE, colorEdge = TRUE) 
    c3=cnetplot(edox,color.params=list(foldChange=input,edge=T),
                layout.params=list(layout='circle'),
                cex.params=list(cex_category=1, category_label=1,gene_label=0.5))
    ggsave(c3,filename = paste0(save_figure_dir,'go_enrich_cnetplot.pdf'),width = 8,height=8)
   
    print('==========Enrichment Analysis, done!===============================')
    
 
  } else if(method == "KEGG" ){
    print('==========Enrichment Analysis using KEGG, start!===============================')
    
    #########################KEGG###################################################
    #############1####################################################
    if(file.exists(paste0(result_dir,'KEGG_result'))){
      KEGG_result_dir=paste0(result_dir,'KEGG_result','/')
    }else{
      dir.create(paste0(result_dir,'KEGG_result'),showWarnings = F,recursive = T)
      KEGG_result_dir=paste0(result_dir,'KEGG_result','/')
    }
    
    kk=enrichKEGG(gene= gene,
                  organism     = KEGG_organism,
                  pvalueCutoff = pvalue)
    
    pdf(paste0(save_figure_dir,'/kegg_enrich_barplot.pdf'),width=6,height=6)
    print(barplot(kk,showCategory=10))
    dev.off()
    
    pdf(paste0(save_figure_dir,'/kegg_enrich_dotplot.pdf'),width=6,height=6)
    print(dotplot(kk,showCategory=10))
    dev.off()
    
    gsea_input=sort(input,decreasing = T)
    ##########################KEGG pathway gene set enrichment analysis
    kk2 = gseKEGG(geneList = gsea_input,
                  organism = KEGG_organism,
                  pvalueCutoff = 1)
    
    id_kk=kk2$ID
   
    
    k1=gseaplot2(kk2,1)
    ggsave(k1,filename = paste0(save_figure_dir,'kegg_gsea_',id_kk[kegg_path_i],'.pdf'),width=4,height=4)
   
   
    k2=gseaplot2(kk2,2)
    ggsave(k2,filename = paste0(save_figure_dir,'kegg_gsea_',id_kk[kegg_path_j],'.pdf'),width=4,height=4)
    
    write.table(kk,sep=',',file=paste0(KEGG_result_dir,'kegg.csv'))
    write.table(kk2,sep=',',file=paste0(KEGG_result_dir,'GSEA_kegg_result.csv'))
  
    setwd(KEGG_result_dir)
    
    
    path1=pathview(gene.data  = gsea_input,
                   pathway.id = id_kk[kegg_path_i],
                   species    = KEGG_organism,
                   limit      = list(gene=max(abs(gsea_input)), cpd=1))
    path2=pathview(gene.data  = gsea_input,
                   pathway.id = id_kk[kegg_path_j],
                   species    = KEGG_organism,
                   limit      = list(gene=max(abs(gsea_input)), cpd=1))
    
    print('==========Enrichment Analysis, done!===============================')
    
    
  } else {
    print("Please select one method correctly!, You can choose GO or KEGG.")
  }
  
  
  
  
  
}