#!/bin/bash

source /cluster/home/futing/miniforge-pypy3/etc/profile.d/conda.sh
conda activate scRNAseq

# 设定变量
FASTQ_DIR=$1
if [ ! -d "$FASTQ_DIR" ]; then
    echo "Error: FASTQ directory does not exist."
    exit 1
fi

mkdir -p ${FASTQ_DIR}/{fastqc_before,fastqc_filt,trimmed,aligned,rsem_out}
TRIMMED_DIR=${FASTQ_DIR}/trimmed
ALIGN_DIR=${FASTQ_DIR}/aligned

REF_GENOME="/cluster/home/futing/ref_genome/hg38_gencode/hg38.fa"
GTF="/cluster/home/futing/ref_genome/hg38_gencode/gencode.v43.annotation.gtf"
STAR_INDEX="/cluster/home/futing/ref_genome/hg38_gencode/STAR_711b"

# Step 1: get the name & make dir
cd ${FASTQ_DIR}
rename fq.gz fastq.gz *fq.gz
ls *.fastq.gz | cut -d"." -f1 > filename.txt

# 逐行读取 filename.txt 中的样本名称
cat filename.txt | while read i
do
    # Step 3: 序列比对
    echo "Running STAR..."
    trimmed_fq1=${TRIMMED_DIR}/${i}_trimmed.fastq.gz
    STAR --genomeDir ${STAR_INDEX} --readFilesIn ${trimmed_fq1} \
        --outSAMtype BAM SortedByCoordinate \
        --quantMode GeneCounts TranscriptomeSAM \
        --readFilesCommand zcat \
        --runThreadN 20 --outFileNamePrefix $ALIGN_DIR/${i}

    # 计算基因表达量
    echo "Running featureCounts..."
    featureCounts -T 20 -a ${GTF} -o $ALIGN_DIR/counts.txt $ALIGN_DIR/${i}Aligned.sortedByCoord.out.bam

    echo "Running RSEM..."
    rsem-calculate-expression --no-bam-output --alignments -p 20 \
        ${ALIGN_DIR}/${i}Aligned.toTranscriptome.out.bam \
        /cluster/home/futing/ref_genome/hg38_gencode/RSEM/RSEM \
        ${FASTQ_DIR}/rsem_out/${i}
done

multiqc -o ${FASTQ_DIR}/fastqc_before ${FASTQ_DIR}/fastqc_before/*zip
multiqc -o ${FASTQ_DIR}/fastqc_filt ${FASTQ_DIR}/fastqc_filt/*_trimmed*.zip

echo "RNA-seq analysis completed!"
