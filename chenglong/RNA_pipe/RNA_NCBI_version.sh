#!/bin/bash

##usage:sh /cluster/home/chenglong/pipeline_suc/RNA_pipe/RNA_NCBI_version.sh $thread
source activate /cluster/home/chenglong/miniconda3/envs/RNA_seq

thread=$1
star_indexpath="/cluster/share/ref_genome/hg38/index/star"
feature_count_gtf="/cluster/share/ref_genome/hg38/annotation/gencode.v38.annotation.gtf"
pcg_data="/cluster/share/ref_genome/hg38/annotation/gencode.v38.gene/pcg.bed"


ls *.R1.fastq.gz | cut -d "." -f1 > filename.txt
samples_num=`cat filename.txt | wc -l`
end_col=`expr ${samples_num} + 6`
mkdir ./star_out

cat filename.txt | while read i
do
	##alignment
	STAR \
	--genomeDir ${star_indexpath} \
	--readFilesCommand gunzip -c \
	--readFilesIn ./${i}.R1.fastq.gz ./${i}.R2.fastq.gz \
	--runThreadN ${thread} \
	--runMode alignReads \
	--outSAMtype BAM SortedByCoordinate \
	--twopassMode Basic \
	--outFileNamePrefix ./star_out/${i}_
	
done

##feature_count
cd ./star_out
featureCounts -T 32 -a ${feature_count_gtf} -o ../RNA_raw_count.txt -p -B -C -t exon -g gene_id ./*Aligned.sortedByCoord.out.bam
cd ..

##cut columns and rename samples_name
awk '{if(NR > 1)print}' RNA_raw_count.txt | cut -f 1,6-${end_col} > RNA_count_and_length.txt
sed -i '1s/_Aligned.sortedByCoord.out.bam//g' RNA_count_and_length.txt
sed -i '1s/\.\///g' RNA_count_and_length.txt

##grep protein-coding gene(19955-25) and add gene symbol.(convert the matrix to origin_count.rda and .txt file)
Rscript /cluster/home/chenglong/pipeline_suc/RNA_pipe/RNA_matrix_rebuild.R

