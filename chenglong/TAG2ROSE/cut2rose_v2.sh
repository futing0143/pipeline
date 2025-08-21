#!/bin/bash
##usage: sh /cluster/home/chenglong/pipeline_suc/TAG2ROSE/cut2rose_v2.sh $thread [IgG/no]

source activate /cluster/home/chenglong/miniconda3/envs/tag2rose

indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
chromosize="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"
TSS_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/gencode_v38tss.bed"
enhancer_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/enhancer_hg38.bed"
ROSE_annotation_path="/cluster/home/chenglong/ROSE-master/annotation"
filename="filename"
thread=$1
IgG_flag=$2


rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
cp -r $ROSE_annotation_path ./

mkdir -p ./{fastqc,fastp_report,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,rose,reads_flow}

cat ${filename}.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*
	
	##filtrate data
	fastp -i ${i}.R1.fastq.gz -I ${i}.R2.fastq.gz -o ${i}_fil.R1.fastq.gz -O ${i}_fil.R2.fastq.gz -j ./fastp_report/${i}_fastp.json -h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 25 -u 20 -l 75 -3 -W 4 -M 25 -w 8
	
	##QC after filtration
	fastqc -o ./fastqc_filt ./${i}_fil*
	
	##bowtie2 alignment
	bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $thread -x ${indexpath} -1 ${i}_fil.R1.fastq.gz -2 ${i}_fil.R2.fastq.gz -S ./alignment/${i}_bowtie2.sam &> ./alignment/${i}_bowtie2.txt
	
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
	
	##reads statistics
	fastq-count ${i}.R1.fastq.gz ${i}.R2.fastq.gz > ./reads_flow/${i}_statistics.txt
	fastq-count ${i}_fil.R1.fastq.gz ${i}_fil.R2.fastq.gz >> ./reads_flow/${i}_statistics.txt
	samtools flagstat ./alignment/${i}_bowtie2.sam >> ./reads_flow/${i}_statistics.txt
	samtools flagstat ./bam_files/${i}.rmdup_sorted.bam >> ./reads_flow/${i}_statistics.txt
	
	##build table
	echo "process,reads_number,left_percentage,total_percentage" > ./reads_flow/${i}_reads_flow.csv
	a_1=`head -n 1 ./reads_flow/${i}_statistics.txt | awk -F "," '{print $2}' | tr -cd "[0-9]"`
	echo "origin",$a_1,1,1 >> ./reads_flow/${i}_reads_flow.csv
	b_1=`head -n 2 ./reads_flow/${i}_statistics.txt | tail -n 1 | awk -F "," '{print $2}' | tr -cd "[0-9]"`
	b_2=$(printf "%.5f" `echo "scale=5;$b_1/$a_1"|bc`)
	b_3=$(printf "%.5f" `echo "scale=5;$b_1/$a_1"|bc`)
	echo "fastp",$b_1,$b_2,$b_3 >> ./reads_flow/${i}_reads_flow.csv
	c_1=`cat ./reads_flow/${i}_statistics.txt | grep "mapped" | grep "%" | head -n 1 | awk -F "+" '{print $1}'`
	c_2=$(printf "%.5f" `echo "scale=5;$c_1/$b_1"|bc`)
	c_3=$(printf "%.5f" `echo "scale=5;$c_1/$a_1"|bc`)
	echo "bowtie2",$c_1,$c_2,$c_3 >> ./reads_flow/${i}_reads_flow.csv
	d_1=`cat ./reads_flow/${i}_statistics.txt | grep "mapped" | grep "%" | tail -n 1 | awk -F "+" '{print $1}'`
	d_2=$(printf "%.5f" `echo "scale=5;$d_1/$c_1"|bc`)
	d_3=$(printf "%.5f" `echo "scale=5;$d_1/$a_1"|bc`)
	echo "picard",$d_1,$d_2,$d_3 >> ./reads_flow/${i}_reads_flow.csv
done

multiqc -o ./fastqc ./fastqc/*zip
multiqc -o ./fastqc_filt ./fastqc_filt/*zip
##2 cycles for downstream IgG as input

##heatmap in TSS and enhancer region
##TSS
computeMatrix reference-point -p $thread --referencePoint center -b 3000 -a 3000 -R $TSS_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/TSS_center.gz  --outFileSortedRegions ./heatmap/TSScenter.genes.bed
plotHeatmap -m ./heatmap/TSS_center.gz -out ./heatmap/TSS_center.png

##enhancer
computeMatrix reference-point -p $thread --referencePoint center -b 3000 -a 3000 -R $enhancer_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/enhancer_center.gz  --outFileSortedRegions ./heatmap/enhancer_center.genes.bed
plotHeatmap -m ./heatmap/enhancer_center.gz -out ./heatmap/enhancer_center.png


##IgG choice
if [ $IgG_flag = "IgG" ]
then
	cat ${filename}.txt | grep -v IgG | while read i
	do
		##macs2 call peak
		macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -g hs -f BAMPE -n ${i} --outdir ./macs2 -q 0.05
		
		##trans format for ROSE(and filtrate pvalue < 1e-9)
		grep chr ./macs2/${i}_peaks.narrowPeak | awk '$8>9' > ./macs2/${i}_peaks_narrowPeak.bed
		
		##run ROSE
		ROSE_main.py -g HG38 -i ./macs2/${i}_peaks_narrowPeak.bed -r ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
		
	done
fi

##no IgG choice:
if [ $IgG_flag = "no" ]
then
	cat ${filename}.txt | while read i
	do
		##macs2 call peak without IgG
		macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -g hs -f BAMPE -n ${i} --outdir ./macs2 -q 0.05
			
		##trans format for ROSE(and filtrate pvalue < 1e-9)
		grep chr ./macs2/${i}_peaks.narrowPeak | awk '$8>9' > ./macs2/${i}_peaks_narrowPeak.bed
		
		##run ROSE without IgG
		ROSE_main.py -g HG38 -i ./macs2/${i}_peaks_narrowPeak.bed -r ./bam_files/${i}.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
		
	done
fi

