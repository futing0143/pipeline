#!/bin/bash
##usage: sh /cluster/home/chenglong/pipeline_suc/TAG2ROSE/cut2rose.sh $thread
source activate /cluster/home/chenglong/miniconda3/envs/tag2rose
indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
chromosize="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"

TSS_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/gencode_v38tss.bed"
enhancer_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/enhancer_hg38.bed"
ROSE_annotation_path="/cluster/home/chenglong/ROSE-master/annotation"

filename="filename"


rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
cp -r $ROSE_annotation_path ./

mkdir -p ./{fastqc,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,rose}

cat ${filename}.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*
	
	##filtrate data
	fastp -i ${i}.R1.fastq.gz -I ${i}.R2.fastq.gz -o ${i}_fil.R1.fastq.gz -O ${i}_fil.R2.fastq.gz -t 2 -T 2 -q 25 -u 20 -l 75 -3 -W 4 -M 25 -w 8
	
	##QC after filtration
	fastqc -o ./fastqc_filt ./${i}_fil*
	
	##bowtie2 alignment
	bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $1 -x ${indexpath} -1 ${i}_fil.R1.fastq.gz -2 ${i}_fil.R2.fastq.gz -S ./alignment/${i}_bowtie2.sam &> ./alignment/${i}_bowtie2.txt
	
	##assess mapped fragment size distribution
	samtools view -F 4 ./alignment/${i}_bowtie2.sam |awk -F'\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' > ./fragmentLen/${i}_fragmentLen.txt
	
	##sam to bam
	samtools view -bS -F 4 ./alignment/${i}_bowtie2.sam > ./bam_files/${i}_bowtie2.mapped.bam
	
	##sort bam
	samtools sort -o ./bam_files/${i}.sorted.bam ./bam_files/${i}_bowtie2.mapped.bam
	
	##make index for sorted bam
	samtools index ./bam_files/${i}.sorted.bam
	
	##remove PCR duplicate
	picard MarkDuplicates -I ./bam_files/${i}.sorted.bam -O ./bam_files/${i}.rmdup_sorted.bam --REMOVE_DUPLICATES true --METRICS_FILE ./bam_files/${i}.rmdup.txt --VALIDATION_STRINGENCY LENIENT --QUIET true
	
	##remake index for rmdup bam files
	samtools index ./bam_files/${i}.rmdup_sorted.bam
	
	##bigwig
	bamCoverage -b ./bam_files/${i}.rmdup_sorted.bam -o ./bigwig/${i}.rpkm.bw --normalizeUsing RPKM

done

multiqc -o ./fastqc ./fastqc/*zip
multiqc -o ./fastqc_filt ./fastqc_filt/*zip
##2 cycles for downstream IgG as input

##heatmap in TSS and enhancer region
##TSS
computeMatrix reference-point -p $1 --referencePoint center -b 3000 -a 3000 -R $TSS_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/TSS_center.gz  --outFileSortedRegions ./heatmap/TSScenter.genes.bed
plotHeatmap -m ./heatmap/TSS_center.gz -out ./heatmap/TSS_center.png

##enhancer
computeMatrix reference-point -p $1 --referencePoint center -b 3000 -a 3000 -R $enhancer_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/enhancer_center.gz  --outFileSortedRegions ./heatmap/enhancer_center.genes.bed
plotHeatmap -m ./heatmap/enhancer_center.gz -out ./heatmap/enhancer_center.png

cat ${filename}.txt | grep -v IgG | while read i
do
	##macs2 call peak
	macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -g hs -f BAMPE -n ${i} --outdir ./macs2 -q 0.05
	
	##trans format for ROSE(and filtrate pvalue < 1e-9)
	grep chr ./macs2/${i}_peaks.narrowPeak | awk '$8>9' > ./macs2/${i}_peaks_narrowPeak.bed
	
	##run ROSE
	ROSE_main.py -g HG38 -i ./macs2/${i}_peaks_narrowPeak.bed -r ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -o ./rose -s 12500 -t 2500

done
