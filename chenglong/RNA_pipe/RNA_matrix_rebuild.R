#!/cluster/home/chenglong/miniconda3/envs/RNA_seq/bin/R
#generate protein-coding gene matrix for samples with raw count.

countnlen <- read.table("./RNA_count_and_length.txt",header = T)
map_relation <- read.table("/cluster/home/chenglong/reference/gencode_v38_pcg_2col_19930.txt",header = F)
colnames(map_relation) <- c("Geneid","symbol")
countnlen <- countnlen[which(countnlen$Geneid%in%map_relation$Geneid),]
count_final <- merge(countnlen,map_relation,by="Geneid")
rownames(count_final) <- count_final$Geneid
count_final$Geneid <- count_final$symbol
count_final <- count_final[,-grep("symbol",colnames(count_final))]
colnames(count_final)[1] <- "Symbol"

write.table(count_final,file = "./origin_count.txt", sep ="\t", row.names =T, col.names =T, quote =F)
save(count_final,file = "./origin_count.rda")
