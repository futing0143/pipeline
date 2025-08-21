#!/bin/bash

##usage:sh /cluster/home/chenglong/pipeline_suc/RNA_pipe/RNA_pipe.sh $thread
source activate /cluster/home/chenglong/miniconda3/envs/RNA_seq

thread=${1:-50}
retain_temp_file_flag=${2:-no}

filename="filename"
star_indexpath="/cluster/share/ref_genome/hg38/index/star"
rsem_index="/cluster/share/ref_genome/hg38/index/rsem/hg38_rsem"
feature_count_gtf="/cluster/share/ref_genome/hg38/annotation/gencode.v38.annotation.gtf"
pcg_data="/cluster/share/ref_genome/hg38/annotation/gencode.v38.gene/pcg.bed"

fastq_path=`find . -name *fastq.gz`
uniq_path=`dirname ${fastq_path} | uniq`
samples_num=`echo "${uniq_path}" | wc -l`
end_col=`expr ${samples_num} + 6`

for j in ${uniq_path}
do
	cd ${j}
	rename _R1 .R1 *fastq.gz
	rename _R2 .R2 *fastq.gz
	ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
	
	mkdir -p ./{fastqc,trim,star_out}
	
	cat ${filename}.txt | while read i
	do
		##QC before filtration
		fastqc -o ./fastqc ./${i}*gz
		
		##filtrate data
		trim_galore -q 25 --phred33 --length 50 -e 0.1 --stringency 3 --paired -o ./trim ${i}.R1.fastq.gz ${i}.R2.fastq.gz
		
		##qc after filtrate
		fastqc -o ./fastqc ./trim/${i}*gz
		
		##alignment
		STAR \
		--genomeDir ${star_indexpath} \
		--readFilesCommand gunzip -c \
		--readFilesIn ./trim/${i}*val_1* ./trim/${i}*val_2* \
		--runThreadN 50 \
		--runMode alignReads \
		--outSAMtype BAM SortedByCoordinate \
		--twopassMode Basic \
		--quantMode TranscriptomeSAM GeneCounts \
		--outBAMsortingThreadN 5 \
		--outFileNamePrefix ./star_out/${i}_

		##rsem count(can't ouput raw count,I decide to annotate it.)
		#rsem-calculate-expression \
		# --no-bam-output -p ${thread} \
		#--alignments --paired-end \
		#./star_out/${i}_Aligned.toTranscriptome.out.bam \
		#${rsem_index} ./rsem_out/${i}
	
	done

	cd ..
done

##feature_count
featureCounts -T 32 -a ${feature_count_gtf} -o ./RNA_raw_count.txt -p -B -C -t exon -g gene_id `find . -name *Aligned.sortedByCoord.out.bam`

##cut columns and rename samples_name
awk '{if(NR > 1)print}' RNA_raw_count.txt | cut -f 1,6-${end_col} > RNA_count_and_length.txt

for i in `head -n1 RNA_count_and_length.txt`; do if [[ ${i} != "Geneid" && ${i} != "Length" ]]; then header_str=`echo ${i} | cut -d "/" -f2`; else header_str=${i}; fi; echo ${header_str}; done > RNA_header.txt

paste -s -d "\t" RNA_header.txt > RNA_header2.txt

sed -n '2,$p' RNA_count_and_length.txt >> RNA_header2.txt

rm RNA_header.txt
rm RNA_count_and_length.txt
mv RNA_header2.txt RNA_count_and_length.txt

##grep protein-coding gene(19955-25) and add gene symbol.(convert the matrix to origin_count.rda and .txt file)
Rscript /cluster/home/chenglong/pipeline_suc/RNA_pipe/RNA_matrix_rebuild.R

##remove not necessary files
if [ $retain_temp_file_flag = "no" ];then
	find . -name "*_val_[1-2].fq.gz" | xargs rm
fi
