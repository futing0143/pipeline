#!/bin/bash
##usage: sh cuttag_v5.sh [no/scale] [no/IgG] [thread]
source activate /cluster/home/chenglong/miniconda3/envs/cuttag
filepath='.'
indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
chromosize="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"
spikeInRef="/cluster/cache/Ecoli//bowtie2Index/Ecoli"
filename="filename"
thread=$3

rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt

mkdir -p ${filepath}/{fastqc,alignment,bed_files,bam_files,bedgraph,optional,fragmentLen,macs2,bigwig}

cat ${filename}.txt | while read i
do
###QC
	fastqc -o ${filepath}/fastqc ${filepath}/*${i}*

###Bowtie2 alignment
	bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $thread -x ${indexpath} -1 ${i}.R1.fastq.gz -2 ${i}.R2.fastq.gz -S ${filepath}/alignment/${i}_bowtie2.sam &> ${filepath}/alignment/${i}_bowtie2.txt


###Assess mapped fragment size distribution
	samtools view -F 4 ${filepath}/alignment/${i}_bowtie2.sam |awk -F'\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' > ${filepath}/fragmentLen/${i}_fragmentLen.txt

##sam2bam
	samtools view -bS -F 4 ${filepath}/alignment/${i}_bowtie2.sam >${filepath}/bam_files/${i}_bowtie2.mapped.bam
###bam2bed
	bedtools bamtobed -i ${filepath}/bam_files/${i}_bowtie2.mapped.bam -bedpe >${filepath}/bed_files/${i}_bowtie2.bed
###check
	awk '$1==$4 && $6-$2 < 1000 {print $0}' ${filepath}/bed_files/${i}_bowtie2.bed >${filepath}/bed_files/${i}_bowtie2.clean.bed
###related
	cut -f 1,2,6 ${filepath}/bed_files/${i}_bowtie2.clean.bed | sort -k1,1 -k2,2n -k3,3n >${filepath}/bed_files/${i}_bowtie2.fragments.bed
##statistics information
	binlen=500
	awk -v w=$binlen '{print $1, int(($2 + $3)/(2*w))*w + w/2}' ${filepath}/bed_files/${i}_bowtie2.fragments.bed | sort -k1,1V -k2,2n | uniq -c | awk -v OFS="\t" '{print $2, $3, $1}'| sort -k1,1V -k2,2n > ${filepath}/bed_files/${i}_bowtie2.fragmentsCount.bin$binlen.bed 

###Spike-in calibrationbedgraph(If you add spike-in as scale_factor ,use the annotated line, or you don't need to change it.)

	if [ $1 = scale ]
	then
		##spike-in
		bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $thread -x ${spikeInRef} -1 ${i}.R1.fastq.gz -2 ${i}.R2.fastq.gz -S ${filepath}/alignment/${i}_bowtie2_spikeIn.sam &> ${filepath}/alignment/${i}_bowtie2_spikeIn.txt		
		
		###seqDepth
		seqDepthDouble=`samtools view -F 4 ${filepath}/alignment/${i}_bowtie2_spikeIn.sam | wc -l`
		seqDepth=$((seqDepthDouble/2))
		echo $seqDepth > ${filepath}/alignment/${i}_bowtie2_spikeIn.seqDepth
		
		scale_factor=`echo "10000 / $seqDepth" | bc -l`
		bedtools genomecov -bg -scale $scale_factor -i ${filepath}/bed_files/${i}_bowtie2.fragments.bed -g ${chromosize}  > ${filepath}/bedgraph/${i}_bowtie2.fragments.normalized.bedgraph

	else	
		bedtools genomecov -bg -i ${filepath}/bed_files/${i}_bowtie2.fragments.bed -g ${chromosize}  > ${filepath}/bedgraph/${i}_bowtie2.fragments.normalized.bedgraph
	fi
	
###sort bam2bw
	samtools sort -o ${filepath}/bigwig/${i}.sorted.bam ${filepath}/bam_files/${i}_bowtie2.mapped.bam
	samtools index ${filepath}/bigwig/${i}.sorted.bam
	bamCoverage -b ${filepath}/bigwig/${i}.sorted.bam -o ${filepath}/bigwig/${i}.raw.bw
	
done

##The following recycle depend on if you have IgG control group.

if [ $2 = IgG ]
then
	cat ${filename}.txt | grep -v IgG | while read i
	do
		macs2 callpeak -t ${filepath}/bigwig/${i}.sorted.bam -c ${filepath}/bigwig/*IgG*.sorted.bam -g hs -f BAMPE -n ${i}_macs2_peak_q0.1 --outdir ${filepath}/macs2 -q 0.1 --keep-dup all
	done
else
	cat ${filename}.txt | while read i
	do
		macs2 callpeak -t ${filepath}/bigwig/${i}.sorted.bam -g hs -f BAMPE -n ${i}_macs2_peak_q0.1 --outdir ${filepath}/macs2 -q 0.1 --keep-dup all
	done
fi


#Following lines haven't been tested.

###Heatmap over transcription units(TSS to TES in the heatmap). 
##(related to the bed file in -R parameter you choose,I decide to annotate this.)
:<<!
computeMatrix scale-regions -S ${filepath}/bigwig/*.raw.bw -R ${filepath}/hgTables.bed --beforeRegionStartLength 3000 --regionBodyLength 5000 --afterRegionStartLength 3000 --skipZeros -o ${filepath}/matrix_gene.mat.gz -p $thread --missingDataAsZero
plotHeatmap -m ${filepath}/matrix_gene.mat.gz -out ${filepath}/Histone_gene.png --sortUsing sum
!
