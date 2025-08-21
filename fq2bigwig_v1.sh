#!/bin/bash
#################################################
# 这个脚本整合trim_galore, fastqc, bowtie2, samtools, picard, bamCoverage

#################################################
FASTQ_DIR=$1
OUT_NAME=$2

#necessary file index
REF_GENOME="/cluster/share/ref_genome/GRCh38.p13/index/bowtie2/GRCh38.p13.fa"
#"/cluster/share/ref_genome/hg38/index/bowtie2/"
#"/cluster/share/ref_genome/hg38/index/bwa/"
#"/cluster/share/ref_genome/GRCh38.p13/index/bowtie2/GRCh38.p13.fa"

# Step 1: get the name & make dir
cd ${FASTQ_DIR}
rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
rename _1 .R1 *fastq.gz
rename _2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
mkdir -p ${FASTQ_DIR}/{fastqc,filter,fastqc_filt,bam_files,bigwig}

cat filename.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*.fastq.gz
	trim_galore --phred33 -q 20 --length 20 --stringency 3 -e 0.1 --fastqc --paired -o ${FASTQ_DIR}/filter ${i}.R1.fastq.gz ${i}.R2.fastq.gz
	echo "filter completed!"
	
	# Step 2: qc
    fastqc ${FASTQ_DIR}/filter/*.gz -o ${FASTQ_DIR}/fastqc_filt
    multiqc -o ./fastqc ./fastqc/*zip
    multiqc -o ./fastqc_filt ./fastqc_filt/*zip
    echo "qc completed"
    
    # Step 3: Read bam_files
    bowtie2 -x ${REF_GENOME} -U $FASTQ_DIR/filter/*.gz | samtools view -bS > ${FASTQ_DIR}/bam_files/aligned.bam
    samtools sort ${FASTQ_DIR}/bam_files/aligned.bam -o ${FASTQ_DIR}/bam_files/sorted.bam
    samtools index ${FASTQ_DIR}/bam_files/sorted.bam

    # Step 4: Preprocessing
    picard MarkDuplicates I=${FASTQ_DIR}/bam_files/sorted.bam O=${FASTQ_DIR}/bam_files/dedup.bam M=${FASTQ_DIR}/bam_files/metrics.txt REMOVE_DUPLICATES=true
    samtools index ${FASTQ_DIR}/bam_files/dedup.bam
    samtools view -F 0x200 -q 30 ${FASTQ_DIR}/bam_files/dedup.bam -b | samtools view -h - | grep -v "Mt" | grep -v "Pt" \
    | samtools view -b -o ${FASTQ_DIR}/bam_files/${OUT_NAME}_final.bam
    samtools index ${FASTQ_DIR}/bam_files/${OUT_NAME}_final.bam

    # Step 5: BAM2BigWIg 
    bamCoverage -b ${FASTQ_DIR}/bam_files/${OUT_NAME}_final.bam -o ${FASTQ_DIR}/bigwig/${OUT_NAME}_final.bw --normalizeUsing RPKM
    echo "BAM2BigWig completed!"

done


# Cleanup intermediate files
#rm ${FASTQ_DIR}/bam_files/aligned.bam ${FASTQ_DIR}/bam_files/sorted.bam ${FASTQ_DIR}/bam_files/sorted.bam.bai ${FASTQ_DIR}/bam_files/dedup.bam ${FASTQ_DIR}/bam_files/dedup.bam.bai 
#rm ${FASTQ_DIR}/bam_files/final.bam ${FASTQ_DIR}/bam_files/final.bam.bai
echo "fastq 2 bigwig  completed!"