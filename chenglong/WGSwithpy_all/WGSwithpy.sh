#!/bin/bash

##usage:
##sh ~/pipeline_suc/WGSwithpy_all/WGSwithpy.sh
filepath='.'
hg38_indexpath="/cluster/share/ref_genome/hg38/index/bwa/hg38"
hg19_indexpath="/cluster/home/chenglong/reference/bwa_hg19_index/hg19"
filename="filename"
thread=50

mkdir -p ${filepath}/{bam_file,py_out}

rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt

cat ${filename}.txt | while read i
do
	bwa mem -t ${thread} ${hg38_indexpath} ${i}.R1.fastq.gz ${i}.R2.fastq.gz | samtools view -Shb - > ${filepath}/bam_file/${i}_unsorted.bam 
	##hg19
	#bwa mem -t ${thread} ${hg19_indexpath} ${i}.R1.fastq.gz ${i}.R2.fastq.gz | samtools view -Shb - > ${filepath}/bam_file/${i}_unsorted.bam
	
	#SE: 
	#bwa mem -t ${thread} ${???indexpath} ${i}.fastq.gz | samtools view -Shb - > ${filepath}/bam_file/${i}_unsorted.bam
        
	samtools fixmate --threads ${thread} -m ${filepath}/bam_file/${i}_unsorted.bam - \
        |samtools sort --threads ${thread} -T ./ - \
        |samtools markdup --threads ${thread} -T ./ -S -s - ${filepath}/bam_file/${i}.bam
        samtools index ${filepath}/bam_file/${i}.bam
	source activate /cluster/home/chenglong/miniconda3/envs/ask
	python ~/ask-main/ask/ask_cmd.py -i ${filepath}/bam_file/${i}.bam -o ${filepath}/py_out/${i} -g hg38
	##hg19
	#python ~/ask-main/ask/ask_cmd.py -i ${filepath}/bam_file/${i}.bam -o ${filepath}/py_out/${i} -g hg19
	
	#ATAC OR ChIP: 
	#python ~/ask-main/ask/ask_cmd.py -i ${filepath}/bam_file/${i}.bam -o ${filepath}/py_out/${i} -g hg38 -d bias
	
	conda deactivate
done
