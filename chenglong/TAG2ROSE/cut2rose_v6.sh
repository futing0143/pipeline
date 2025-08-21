#!/bin/bash

#################################################################################################
#Usage: sh /cluster/home/chenglong/pipeline_suc/TAG2ROSE/cut2rose_v6.sh {[normal(default)/histone] [50(d)] [no(d)/IgG] [homo(d)/mus] [paired(d)/single]}
#If you choose default parameters as input, you can omit the parameters in "{}".
#If you need change some parameters,for example:
#sh /cluster/home/chenglong/pipeline_suc/TAG2ROSE/cut2rose_v6.sh "" 30 "" "" ""
#################################################################################################


#################################################################################################
#RESTRICTION:
#
#1.rename module restrict: 
#For PE,only can capture _R1.fastq.gz or .R1.fastq.gz files' prefix,
#and the prefix doesn't contain "." (both of PE and SE),otherwise you need to rename by yourself.
#
#2.IgG_flag restrict:
#only can caputure "IgG" strings in filename,so you need to ensure you IgG file contain 
#this strings；and only 1 IgG file is supported, if you have multiple IgG files,you also 
#need to build map relationship by yourself.
#
#3.part of parameter combination unavailable.
#"histone" choice can only be input with "homo","paired".
#
#4.histone choice can only output broadPeak without summit sites.(find motif use "normal" parameter)
##################################################################################################


source activate /cluster/home/chenglong/miniconda3/envs/tag2rose

protein_type=${1:-normal}
thread=${2:-50}
IgG_flag=${3:-no}
species=${4:-homo}
sequence=${5:-paired}

#necessary file index
chromosize="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"
TSS_BED="/cluster/home/chenglong/reference/pcg_gene_tss_v38.bed"
#enhancer_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/enhancer_hg38.bed"
ROSE_annotation_path="/cluster/home/chenglong/ROSE-master/annotation"
main_chr_list_path="/cluster/home/chenglong/reference/chr_22XY.txt"
#cp -r $ROSE_annotation_path ./
ln -s $ROSE_annotation_path annotation
filename="filename"
wd=`pwd`
wd_name=`basename ${wd}`


#species selection
if [ $species = "homo" ]; then
	indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
elif [ $species = "mus" ]; then
	indexpath="/cluster/home/xinglei/reference_Mus_mm39/mm39"
fi


if [ $sequence = "paired" ]; then
	rename _R1 .R1 *fastq.gz
	rename _R2 .R2 *fastq.gz
	ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
elif [ $sequence = "single" ]; then
	ls *.fastq.gz | cut -d"." -f1 > filename.txt
fi


mkdir -p ./{fastqc,fastp_report,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,rose,reads_flow,all_transfer_result}
mkdir -p ./all_transfer_result/{bigwig,fastp_report,bam_files,fastqc,fastqc_filt,heatmap,macs2,reads_flow,rose}

cat ${filename}.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*.fastq.gz
	
	if [ $sequence = "paired" ]; then
		##filtrate data,PE
		#fastp -i ${i}.R1.fastq.gz -I ${i}.R2.fastq.gz -o ${i}_fil.R1.fastq.gz -O ${i}_fil.R2.fastq.gz -j ./fastp_report/${i}_fastp.json -h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 25 -u 20 -3 -W 4 -M 25 -w 8
		
		##easing the base quality restiction.
		fastp -i ${i}.R1.fastq.gz -I ${i}.R2.fastq.gz -o ${i}_fil.R1.fastq.gz -O ${i}_fil.R2.fastq.gz -j ./fastp_report/${i}_fastp.json -h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 20 -u 40 -3 -W 4 -M 20 -w 8
	elif [ $sequence = "single" ]; then
		##filtrate data,SE
		fastp -i ${i}.R1.fastq.gz -o ${i}_fil.R1.fastq.gz -j ./fastp_report/${i}_fastp.json -h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 25 -u 20 -3 -W 4 -M 25 -w 8
		##easing the base quality restiction.
		#fastp -i ${i}.R1.fastq.gz -o ${i}_fil.R1.fastq.gz -j ./fastp_report/${i}_fastp.json -h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 20 -u 40 -3 -W 4 -M 20 -w 8
	fi

	##QC after filtration
	fastqc -o ./fastqc_filt ./${i}_fil*
	
	if [ $sequence = "paired" ]; then	
		##paried bowtie2 alignment
		bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $thread -x ${indexpath} -1 ${i}_fil.R1.fastq.gz -2 ${i}_fil.R2.fastq.gz -S ./alignment/${i}_bowtie2.sam &> ./alignment/${i}_bowtie2.txt
	elif [ $sequence = "single" ]; then
		##single bowtie2 alignment
		bowtie2 -x ${indexpath} -U ${i}_fil* -S ./alignment/${i}_bowtie2.sam -p $thread &> ./alignment/${i}_bowtie2.txt
	fi 
	
	##filter other chromosomes
	head -n 300 ./alignment/${i}_bowtie2.sam | grep ^@SQ | tr ":" "\t" | cut -f3 | grep -v -w -f ${main_chr_list_path} > ./alignment/del_chr.txt
	grep -v -f ./alignment/del_chr.txt ./alignment/${i}_bowtie2.sam > ./alignment/${i}_bowtie2_fil.sam
	
	##assess mapped fragment size distribution
	samtools view -F 4 ./alignment/${i}_bowtie2_fil.sam | awk -F '\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' > ./fragmentLen/${i}_fragmentLen.txt
	
	##sam to bam
	samtools view -bS -F 4 ./alignment/${i}_bowtie2_fil.sam > ./bam_files/${i}_bowtie2.mapped.bam
	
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
	if [ $sequence = "paired" ]; then
		fastq-count ${i}.R1.fastq.gz ${i}.R2.fastq.gz > ./reads_flow/${i}_statistics.txt
		fastq-count ${i}_fil.R1.fastq.gz ${i}_fil.R2.fastq.gz >> ./reads_flow/${i}_statistics.txt
	elif [ $sequence = "single" ]; then
		fastq-count ${i}*.fastq.gz > ./reads_flow/${i}_statistics.txt
		fastq-count ${i}_fil*fastq.gz >> ./reads_flow/${i}_statistics.txt
	fi
	samtools flagstat ./alignment/${i}_bowtie2_fil.sam >> ./reads_flow/${i}_statistics.txt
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

if [ $species = "homo" ]; then
	##heatmap in TSS and enhancer region
	##TSS
	computeMatrix reference-point -p $thread --referencePoint TSS -b 3000 -a 3000 -R $TSS_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/TSS_center.gz
	plotHeatmap -m ./heatmap/TSS_center.gz -out ./heatmap/TSS_center.png

	##enhancer
	#computeMatrix reference-point -p $thread --referencePoint center -b 6000 -a 6000 -R $enhancer_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/enhancer_center.gz
        #computeMatrix scale-regions -p $thread -b 1000 -a 1000 -R $enhancer_BED -S ./bigwig/*.bw --skipZeros -out ./heatmap/enhancer_center.gz
	#plotHeatmap -m ./heatmap/enhancer_center.gz -out ./heatmap/enhancer_center.png
fi

##IgG choice
if [ $IgG_flag = "IgG" ]; then
	cat ${filename}.txt | grep -v IgG | while read i
	do
		if [ $species = "homo" ]; then
			##macs2 call peak
			##trans format for ROSE(and filtrate pvalue < 1e-9)
			if [ $protein_type = "normal" ]; then
				macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -g hs -f BAM -n ${i} --outdir ./macs2 -q 0.05
				awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.narrowPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
			elif [ $protein_type = "histone" ]; then
				macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -g hs -f BAM -n ${i} --outdir ./macs2 --broad --broad-cutoff 0.05
				awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.broadPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
			fi
			
			e_1=`wc -l ./macs2/${i}_peaks_narrowPeak_fil.bed | awk '{print $1}'`
			echo "peak_n",$e_1 >> ./reads_flow/${i}_reads_flow.csv
			##run ROSE
			ROSE_main.py -g HG38 -i ./macs2/${i}_peaks_narrowPeak_fil.bed -r ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
		elif [ $species = "mus" ]; then
			##macs2 call peak
			macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -g mm -f BAM -n ${i} --outdir ./macs2 -q 0.05
			
			##trans format for ROSE(and filtrate pvalue < 1e-9)
			awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.narrowPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
                        e_1=`wc -l ./macs2/${i}_peaks_narrowPeak_fil.bed | awk '{print $1}'`
                        echo "peak_n",$e_1 >> ./reads_flow/${i}_reads_flow.csv
			##run ROSE
			ROSE_main.py -g MM9 -i ./macs2/${i}_peaks_narrowPeak_fil.bed -r ./bam_files/${i}.rmdup_sorted.bam -c ./bam_files/*IgG*.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
		fi
		
		
	done

##no IgG choice:
elif [ $IgG_flag = "no" ]; then
	cat ${filename}.txt | while read i
	do
		if [ $species = "homo" ]; then
			##macs2 call peak without IgG
			##trans format for ROSE(and filtrate pvalue < 1e-9)
			if [ $protein_type = "normal" ]; then
				macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -g hs -f BAM -n ${i} --outdir ./macs2 -q 0.05
				awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.narrowPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
			elif [ $protein_type = "histone" ]; then
				macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -g hs -f BAM -n ${i} --outdir ./macs2 --broad --broad-cutoff 0.05
				awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.broadPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
			fi
                        
			e_1=`wc -l ./macs2/${i}_peaks_narrowPeak_fil.bed | awk '{print $1}'`
                        echo "peak_n",$e_1 >> ./reads_flow/${i}_reads_flow.csv
			##run ROSE without IgG
			ROSE_main.py -g HG38 -i ./macs2/${i}_peaks_narrowPeak_fil.bed -r ./bam_files/${i}.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
			
		elif [ $species = "mus" ]; then
			##macs2 call peak without IgG
			macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -g mm -f BAM -n ${i} --outdir ./macs2 -q 0.05
			
			##trans format for ROSE(and filtrate pvalue < 1e-9)
			awk -v OFS="\t" '{if($8>9){print $0}}' ./macs2/${i}_peaks.narrowPeak > ./macs2/${i}_peaks_narrowPeak_fil.bed
                        e_1=`wc -l ./macs2/${i}_peaks_narrowPeak_fil.bed | awk '{print $1}'`
                        echo "peak_n",$e_1 >> ./reads_flow/${i}_reads_flow.csv
			##run ROSE without IgG
			ROSE_main.py -g MM9 -i ./macs2/${i}_peaks_narrowPeak_fil.bed -r ./bam_files/${i}.rmdup_sorted.bam -o ./rose -s 12500 -t 2500
		fi
		
	done
fi


##merge all results to a result.tar.gz file.
cp ./bigwig/*bw ./all_transfer_result/bigwig/
cp ./fastp_report/*html ./all_transfer_result/fastp_report/
cp ./bam_files/*txt ./all_transfer_result/bam_files/
cp ./fastqc/*fastqc.html ./all_transfer_result/fastqc/
cp ./fastqc_filt/*fastqc.html ./all_transfer_result/fastqc_filt/
cp ./heatmap/*png ./all_transfer_result/heatmap/
cp ./macs2/*narrowPeak_fil.bed ./all_transfer_result/macs2/
cp ./reads_flow/*csv ./all_transfer_result/reads_flow/
cp ./rose/*png ./all_transfer_result/rose/
cp ./rose/*bed ./all_transfer_result/rose/
tar -zcvf ${wd_name}_result.tar.gz ./all_transfer_result/

#rsync transport
#rsync -P `find . -name *tar.gz` -e "ssh -p 8821" ssy077@biotrainee.cn:/home/data/ssy077/chenglong_transfer
