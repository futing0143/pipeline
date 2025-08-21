#!/bin/bash

##Usage: sh /cluster/home/chenglong/pipeline_suc/atac_pipeline_all/atac_new/ATAC_v3.sh ${thread(d)} ${retain_temp_file_flag(d)}
##d as default,50,you can omit it.
##Built by Xiaorui Zhou and Chenglong Ling on 2022.08.16

source /cluster/home/chenglong/.bashrc
source activate /cluster/home/chenglong/miniconda3/envs/tag2rose

thread=${1:-50}
retain_temp_file_flag=${2:-no}

#necessary file index
indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
chromosize="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"
TSS_BED="/cluster/home/chenglong/reference/pcg_gene_tss_v38.bed"#TSS_heatmap
main_chr_list_path="/cluster/home/chenglong/reference/chr_22XY.txt"#filter other chromosomes
homer_hg38_ref="/cluster/home/chenglong/homer/data/genomes/hg38"##motif
filename="filename"
wd=`pwd`
wd_name=`basename ${wd}`


rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d "." -f1 > filename.txt

mkdir -p ./{fastqc,fastp_report,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,motif,reads_flow,all_transfer_result}
mkdir -p ./all_transfer_result/{fastqc,fastp_report,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,motif,reads_flow}

cat ${filename}.txt | while read i
do
	##QC before filtration
	fastqc -o ./fastqc ./${i}*.fastq.gz
		
	##fastp filtrate
	fastp -i ${i}.R1.fastq.gz -I ${i}.R2.fastq.gz -o ${i}_fil.R1.fastq.gz -O ${i}_fil.R2.fastq.gz -j ./fastp_report/${i}_fastp.json \
	-h ./fastp_report/${i}_fastp.html -t 2 -T 2 -q 20 -u 40 -3 -W 4 -M 20 -w 8
	
	##QC after filtration
	fastqc -o ./fastqc_filt ./${i}_fil*
		
	##bowtie2 mapping
	bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p $thread -x ${indexpath} \
	-1 ${i}_fil.R1.fastq.gz -2 ${i}_fil.R2.fastq.gz -S ./alignment/${i}_bowtie2.sam &> ./alignment/${i}_bowtie2.txt
	
	samtools view -h -F 4 ./alignment/${i}_bowtie2.sam > ./alignment/${i}_bowtie2.mapped.sam
	
	##filter other chromosomes
	head -n 300 ./alignment/${i}_bowtie2.mapped.sam | grep ^@SQ | tr ":" "\t" | cut -f3 | grep -v -w -f ${main_chr_list_path} > ./alignment/${i}_delchr.txt
	grep -v -f ./alignment/${i}_delchr.txt ./alignment/${i}_bowtie2.mapped.sam > ./alignment/${i}_bowtie2_fil.sam
	
	##assess mapped fragment size distribution
	samtools view ./alignment/${i}_bowtie2_fil.sam | awk -F '\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | \
	sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' > ./fragmentLen/${i}_fragmentLen.txt
	
	##sam to bam
	samtools view -bS ./alignment/${i}_bowtie2_fil.sam > ./bam_files/${i}_bowtie2.bam
	
	##sort bam
	samtools sort -o ./bam_files/${i}.sorted.bam ./bam_files/${i}_bowtie2.bam
	
	##make index for sorted bam
	samtools index ./bam_files/${i}.sorted.bam
	
	##remove PCR duplicate
	picard MarkDuplicates -I ./bam_files/${i}.sorted.bam -O ./bam_files/${i}.rmdup_sorted.bam --REMOVE_DUPLICATES true \
	--METRICS_FILE ./bam_files/${i}.rmdup.txt --VALIDATION_STRINGENCY LENIENT --QUIET true
	
	##remake index for rmdup bam files
	samtools index ./bam_files/${i}.rmdup_sorted.bam
	
	##bigwig
	bamCoverage -b ./bam_files/${i}.rmdup_sorted.bam -o ./bigwig/${i}.rpkm.bw --normalizeUsing RPKM
	
	##TSS heatmap
	computeMatrix reference-point -p $thread --referencePoint TSS -b 3000 -a 3000 -R $TSS_BED -S ./bigwig/${i}.rpkm.bw --skipZeros -out ./heatmap/${i}_TSS_center.gz
	plotHeatmap -m ./heatmap/${i}_TSS_center.gz -out ./heatmap/${i}_TSS_center.png
	
	##call peak
	macs2 callpeak -t ./bam_files/${i}.rmdup_sorted.bam -g hs -f BAM --nomodel --shift -100 --extsize 200 -n ${i} --outdir ./macs2 -q 0.05
	cp ./macs2/${i}_peaks.narrowPeak ./macs2/${i}_macs2peak.bed
	
	##motif
	mkdir ./motif/${i}_motif
	/cluster/home/chenglong/miniconda3/envs/tag2rose/bin/findMotifsGenome.pl \
	./macs2/${i}_macs2peak.bed ${homer_hg38_ref} ./motif/${i}_motif/ -size 200 -p ${thread}
	
	##statistic merge(reads_flow)
	###origin
	fastq-count ${i}.R1.fastq.gz ${i}.R2.fastq.gz > ./reads_flow/${i}_statistics.txt
	###fastp filtrate
	fastq-count ${i}_fil.R1.fastq.gz ${i}_fil.R2.fastq.gz >> ./reads_flow/${i}_statistics.txt
	
	##bulid statistic table
	#header line
	echo "process,reads,left_percentage,total_percentage" > ./reads_flow/${i}_reads_flow.csv
	
	#origin_line
	origin_reads=`head -n 1 ./reads_flow/${i}_statistics.txt | awk -F "," '{print $2}' | tr -cd "[0-9]"`
	echo "origin",${origin_reads},1,1 >> ./reads_flow/${i}_reads_flow.csv
	
	#fastp_filtrate line
	fastp_reads=`sed -n '2p' ./reads_flow/${i}_statistics.txt | awk -F "," '{print $2}' | tr -cd "[0-9]"`
	fastp_lpt=$(printf "%.5f" `echo "scale=5;${fastp_reads}/${origin_reads}"|bc`)
	fastp_tpt=${fastp_lpt}
	echo "fastp",${fastp_reads},${fastp_lpt},${fastp_tpt} >> ./reads_flow/${i}_reads_flow.csv
	
	#bowtie2_filtrate_line
	bowtie2_reads=`samtools view -c ./alignment/${i}_bowtie2.mapped.sam`
	bowtie2_lpt=$(printf "%.5f" `echo "scale=5;${bowtie2_reads}/${fastp_reads}"|bc`)
	bowtie2_tpt=$(printf "%.5f" `echo "scale=5;${bowtie2_reads}/${origin_reads}"|bc`)
	echo "bowtie2",${bowtie2_reads},${bowtie2_lpt},${bowtie2_tpt} >> ./reads_flow/${i}_reads_flow.csv
	
	#Non-mitochondrial reads (ratio)
	chrM_reads=`grep -w chrM ./alignment/${i}_bowtie2.mapped.sam | sed -n '2,$p' | wc -l | cut -d " " -f1`
	Non_chrM_reads=`expr ${bowtie2_reads} - ${chrM_reads}`
	Non_mt_ratio=$(printf "%.5f" `echo "scale=5;${Non_chrM_reads}/${bowtie2_reads}"|bc`)
	echo "Non_mt",${Non_chrM_reads},${Non_mt_ratio} >> ./reads_flow/${i}_reads_flow.csv
	
	#main-chr reads (ratio)
	main_chr_reads=`samtools view -c ./alignment/${i}_bowtie2_fil.sam`
	main_chr_ratio=$(printf "%.5f" `echo "scale=5;${main_chr_reads}/${bowtie2_reads}"|bc`)
	echo "main_chr",${main_chr_reads},${main_chr_ratio} >> ./reads_flow/${i}_reads_flow.csv
	
	#picard_filtrate_line
	picard_reads=`samtools view -c ./bam_files/${i}.rmdup_sorted.bam`
	picard_lpt=$(printf "%.5f" `echo "scale=5;${picard_reads}/${main_chr_reads}"|bc`)
	picard_tpt=$(printf "%.5f" `echo "scale=5;${picard_reads}/${origin_reads}"|bc`)
	echo "picard",${picard_reads},${picard_lpt},${picard_tpt} >> ./reads_flow/${i}_reads_flow.csv
	
	#peak number
	peak_n=`wc -l ./macs2/${i}_macs2peak.bed | awk '{print $1}'`
	echo "peak_n",${peak_n} >> ./reads_flow/${i}_reads_flow.csv
	
	#NRF,PBC1,PBC2
	bedtools bamtobed -i ./bam_files/${i}_bowtie2.bam | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$6}' | sort | uniq -c | \
	awk 'BEGIN{frag_all=0;m_all=0;m1=0;m2=0} \
	($1==1){m1=m1+1} ($1==2){m2=m2+1} {m_all=m_all+1} {frag_all=frag_all+$1} \
	END{m1_m2=-1.0; if(m2>0) m1_m2=m1/m2; printf "NRF,%.5f,NRF_ref,0.7\nPBC1,%.5f,PBC1_ref,0.7\nPBC2,%.5f,PBC2_ref,1\n",m_all/frag_all,m1/m_all,m1_m2}' \
	>> ./reads_flow/${i}_reads_flow.csv
	
	#FRiP
	call_peak_reads=${picard_reads}
	reads_in_peak_n=`bedtools sort -i ./macs2/${i}_macs2peak.bed | bedtools merge -i stdin | \
	bedtools intersect -u -nonamecheck -a ./bam_files/${i}.rmdup_sorted.bam -b stdin -ubam | samtools view -c`
	FRiP=$(printf "%.5f" `echo "scale=5;${reads_in_peak_n}/${call_peak_reads}"|bc`)
	echo "FRiP",${FRiP} >> ./reads_flow/${i}_reads_flow.csv
	
done

#merge qc result
multiqc -o ./fastqc ./fastqc/*zip
multiqc -o ./fastqc_filt ./fastqc_filt/*zip

##merge all results to a result.tar.gz file.
cp ./fastqc/*html ./all_transfer_result/fastqc/
cp ./fastp_report/* ./all_transfer_result/fastp_report/
cp ./fastqc_filt/*html ./all_transfer_result/fastqc_filt/
cp ./alignment/*txt ./all_transfer_result/alignment/
cp ./fragmentLen/* ./all_transfer_result/fragmentLen/
cp ./bam_files/*rmdup.txt ./all_transfer_result/bam_files/
cp ./bigwig/*bw ./all_transfer_result/bigwig/
cp ./heatmap/*png ./all_transfer_result/heatmap/
cp ./macs2/*_macs2peak.bed ./all_transfer_result/macs2/
cp -r ./motif/ ./all_transfer_result/motif/
cp ./reads_flow/*csv ./all_transfer_result/reads_flow/
tar -zcvf ${wd_name}_result.tar.gz ./all_transfer_result/{fastqc,fastp_report,fastqc_filt,alignment,fragmentLen,bam_files,bigwig,heatmap,macs2,motif,reads_flow}


##remove not necessary files.
if [ $retain_temp_file_flag = "no" ];then
        rm ./alignment/*sam
        rm ./bam_files/*_bowtie2.bam
        ls ./bam_files/*.sorted.bam* | xargs rm
        ls ./*_fil.R*fastq.gz | xargs rm
fi
