#!/bin/bash
###############################
# 这个脚本整合了trim_galore, bwa, samtools, picard, bamCoverage
###############################
FASTQ_DIR=$1
OUT_NAME=$2

#necessary file index
REF_GENOME="/cluster/home/futing/ref_genome/hg38_primary_assembly/bwa/hg38.fa"
main_chr_list_path="/cluster/home/chenglong/reference/chr_22XY.txt"

# Step 1: get the name & make dir
cd ${FASTQ_DIR}
rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
rename _1 .R1 *fastq.gz
rename _2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
mkdir -p ${FASTQ_DIR}/{fastqc,filter,fastqc_filt,alignment,fragmentLen,bam_files,bigwig}

cat filename.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*.fastq.gz
	
	# Step 1: fastp filtrate t T 线程；q 质量阈值20；u 前20个碱基不参与质量评估；3 去除3端的低质量序列；W去除末端时滑动窗口为4，w去除开头滑动窗口为8；设定去除序列末端低质量碱基的平均质量阈值为20
    trim_galore --phred33 -q 20 --length 20 --stringency 3 -e 0.1 --paired -o ${FASTQ_DIR}/filter ${i}.R1.fastq.gz ${i}.R2.fastq.gz
	echo "filter completed!"
	
	# Step 2: qc
    fastqc ${FASTQ_DIR}/filter/*.gz -o ${FASTQ_DIR}/fastqc_filt
    
    # Step 3: mapping
    bwa mem -M -t 20 ${REF_GENOME} $FASTQ_DIR/filter/*.gz -o ./alignment/${i}.sam &> ./alignment/${i}.txt
    echo "mapping completed"
	
	# Step 4: filter
	#filter other chromosomes
	samtools view -h -F 4 ./alignment/${i}.sam > ./alignment/${i}.mapped.sam
	head -n 300 ./alignment/${i}.mapped.sam | grep ^@SQ | tr ":" "\t" | cut -f3 | grep -v -w -f ${main_chr_list_path} > ./alignment/${i}_delchr.txt
	grep -v -f ./alignment/${i}_delchr.txt ./alignment/${i}.mapped.sam > ./alignment/${i}_fil.sam
	##assess mapped fragment size distribution
	samtools view ./alignment/${i}_fil.sam | awk -F '\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | \
	sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' > ./fragmentLen/${i}_fragmentLen.txt
	
	##sam to bam
	samtools view -bS ./alignment/${i}_fil.sam > ./bam_files/${i}.bam
	samtools sort -o ./bam_files/${i}.sorted.bam ./bam_files/${i}.bam
	samtools index ./bam_files/${i}.sorted.bam
	
	##remove PCR duplicate
	picard MarkDuplicates I=./bam_files/${i}.sorted.bam O=./bam_files/${i}.rmdup_sorted.bam REMOVE_DUPLICATES=true \
	M=./bam_files/${i}.rmdup.txt
	samtools index ./bam_files/${i}.rmdup_sorted.bam

    # Step 5: BAM2BigWIg 
    bamCoverage -b ${FASTQ_DIR}/bam_files/${i}.rmdup_sorted.bam -o ${FASTQ_DIR}/bigwig/${i}.rpkm.bw --normalizeUsing RPKM
    echo "BAM2BigWig completed!"

done


# Cleanup intermediate files
#rm ${FASTQ_DIR}/align/aligned.bam ${FASTQ_DIR}/align/sorted.bam ${FASTQ_DIR}/align/sorted.bam.bai ${FASTQ_DIR}/align/dedup.bam ${FASTQ_DIR}/align/dedup.bam.bai 
#rm ${FASTQ_DIR}/align/final.bam ${FASTQ_DIR}/align/final.bam.bai
echo "ChIP-seq analysis completed!"