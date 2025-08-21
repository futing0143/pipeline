#!/bin/bash

##usage:sh /cluster/home/chenglong/pipeline_suc/RNA_pipe/RNA_pipe.sh $thread

source /cluster/home/futing/miniforge-pypy3/etc/profile.d/conda.sh
conda activate scRNAseq
# 设定变量
FASTQ_DIR=$1
if [ ! -d "$FASTQ_DIR" ]; then
    echo "Error: FASTQ directory does not exist."
    exit 1
fi
cd ${FASTQ_DIR}
gzip *.fastq

rename fq.gz fastq.gz *fq.gz
rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
rename _1 .R1 *fastq.gz
rename _2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt

thread=30
filename=filename.txt
star_indexpath="/cluster/home/futing/ref_genome/hg38_gencode/STAR_711b"
rsem_index="/cluster/home/futing/ref_genome/hg38_gencode/RSEM/RSEM"
feature_count_gtf="/cluster/home/futing/ref_genome/hg38_gencode/gencode.v43.annotation.gtf"

mkdir -p ${FASTQ_DIR}/{fastqc_before,fastqc_filt,trimmed,aligned,rsem_out}
cat ${filename} | while read i
do
    # 质量控制
    echo "Running FastQC..."
    fastqc -o ${FASTQ_DIR}/fastqc_before ${FASTQ_DIR}/${i}.R1.fastq.gz ${FASTQ_DIR}/${i}.R2.fastq.gz
	
	##filtrate data
	trim_galore -q 25 --phred33 --length 50 -e 0.1 --stringency 3 -o ./trimmed ${i}.R1.fastq.gz ${i}.R2.fastq.gz
		
	##qc after filtrate
	fastqc -o ./fastqc_filt ./trimmed/${i}*gz
		
	##alignment
	# trim_galore的输出是fq.gz
	STAR --genomeDir ${star_indexpath} \
		--readFilesCommand zcat \
		--readFilesIn ./trimmed/${i}.R1_trimmed.fq.gz ./trimmed/${i}.R2_trimmed.fq.gz \
		--runThreadN 30 \
		--runMode alignReads \
		--outSAMtype BAM SortedByCoordinate \
		--twopassMode Basic \
		--quantMode TranscriptomeSAM GeneCounts \
		--outBAMsortingThreadN 5 \
		--outFileNamePrefix ./star_out/${i}_

	##rsem count(can't ouput raw count,I decide to annotate it.)
	rsem-calculate-expression --paired-end --no-bam-output -p ${thread} \
	--alignments ./star_out/${i}_Aligned.toTranscriptome.out.bam \
	${rsem_index} ./rsem_out/${i}
	
done


multiqc -o ${FASTQ_DIR}/fastqc_before ${FASTQ_DIR}/fastqc_before/*zip
multiqc -o ${FASTQ_DIR}/fastqc_filt ${FASTQ_DIR}/fastqc_filt/*_trimmed*.zip

##feature_count
#featureCounts -T 32 -a ${feature_count_gtf} -o ./RNA_raw_count.txt -p -B -C -t exon -g gene_id `find . -name *Aligned.sortedByCoord.out.bam`

##cut columns depend on your samples.
#awk '{if(NR > 1)print}' all_read_count.txt | cut -f 1,6,7,8,9,10,11 > RNA_count_and_length.txt
#awk '{if(NR > 1)print}' RNA_raw_count.txt | awk '{$2="";$3="";$4="";$5="";print $0}' > all.count.txt
