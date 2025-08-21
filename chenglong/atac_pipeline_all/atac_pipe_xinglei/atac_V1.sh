#!/bin/bash

#usage: sh ~/pipeline_suc/atac_pipeline_all/atac_pipe_xinglei/atac_V1.sh 20

source activate /cluster/home/chenglong/miniconda3/envs/tag2rose

thread=$1

ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt
#find ./ -name *.R1.fastq.gz > temp_R1.txt
readlink -f ./*.R1.fastq.gz > temp_R1.txt
#find ./ -name *.R2.fastq.gz > temp_R2.txt 
readlink -f ./*.R2.fastq.gz > temp_R2.txt
paste filename.txt temp_R1.txt temp_R2.txt > config.raw
rm temp_R1.txt
rm temp_R2.txt


mkdir -p ./{clean,qc,align,peaks,deeptools_result,tss,R,motif}

 
cat config.raw  | while read id
do 
	echo $id
	arr=($id)
	fq2=${arr[2]}
	fq1=${arr[1]}
	sample=${arr[0]}

	trim_galore --quality 20 --phred33 --length 20 -e 0.1 --stringency 4 --paired -o ./clean $fq1 $fq2

	fastqc -t $thread ./clean/*gz -o ./qc/
done


#find ./clean -name *R1*.fq.gz > temp_R1.txt
readlink -f ./clean/*R1*.fq.gz > temp_R1.txt
#find ./clean -name *R2*.fq.gz > temp_R2.txt
readlink -f ./clean/*R2*.fq.gz > temp_R2.txt
paste filename.txt temp_R1.txt temp_R2.txt > ./config.clean
rm temp_R1.txt
rm temp_R2.txt

indexpath="/cluster/share/ref_genome/hg38/index/bowtie2/hg38"
TSS_BED="/cluster/home/chenglong/data_file/compare_cut_work/heatmap/gencode_v38tss.bed"

cat config.clean | while read id
do 
	echo $id
	arr=($id)
	fq2=${arr[2]}
	fq1=${arr[1]}
	sample=${arr[0]}

	#bowtie2 -p $thread --very-sensitive -X 2000 -x ${indexpath} -1 $fq1 -2 $fq2 | samtools sort -@ ${thread} -O bam -o - > ./align/${sample}.raw.bam	
	
	bowtie2 -p $thread --very-sensitive -X 2000 -x ${indexpath} -1 $fq1 -2 $fq2 -S ./align/${sample}_bowtie2.sam &> ./align/${sample}_bowtie2.txt 
	samtools sort -@ ${thread} -O bam -o ./align/${sample}.raw.bam ./align/${sample}_bowtie2.sam

	samtools index ./align/${sample}.raw.bam
	bedtools bamtobed -i ./align/${sample}.raw.bam  > ./align/${sample}.raw.bed
	samtools flagstat ./align/${sample}.raw.bam > ./align/${sample}.raw.stat	

	##pcr duplicate
	sambamba markdup --overflow-list-size 600000  --tmpdir='./' -r ./align/${sample}.raw.bam  ./align/${sample}.rmdup.bam
	samtools index ./align/${sample}.rmdup.bam
	samtools flagstat ./align/${sample}.rmdup.bam > ./align/${sample}.rmdup.stat

	## Calculate %mtDNA:
	mtReads=$(samtools idxstats  ./align/${sample}.raw.bam | grep 'chrM' | cut -f 3)
	totalReads=$(samtools idxstats  ./align/${sample}.raw.bam | awk '{SUM += $3} END {print SUM}')
	echo '==> mtDNA Content:' $(bc <<< "scale=2;100*$mtReads/$totalReads")'%'  > ./align/${sample}_mtDNA_total.txt

	##chrM
	samtools view -h -f 2 -q 30 ./align/${sample}.rmdup.bam | grep -v chrM | grep chr | samtools sort -O bam -@ ${thread} -o - > ./align/${sample}.last.bam
	samtools index ./align/${sample}.last.bam
	samtools flagstat ./align/${sample}.last.bam > ./align/${sample}.last.stat	
	
	##bed file
	bedtools bamtobed -i  ./align/${sample}.last.bam  >  ./peaks/${sample}.bed 

	##library complexity
	awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$6}' ./align/${sample}.raw.bed |  \
	grep -v 'chrM' | \
	sort |  \
	uniq -c |  \
	awk 'BEGIN{mt=0;m0=0;m1=0;m2=0} ($1==1){m1=m1+1} ($1==2){m2=m2+1} {m0=m0+1} {mt=mt+$1} END{m1_m2=-1.0; if(m2>0) m1_m2=m1/m2; printf "%d\t%d\t%d\t%d\t%f\t%f\t%f\n",mt,m0,m1,m2,m0/mt,m1/m0,m1_m2}' > ./align/${sample}_pbc_qc.txt

	##peak calling
	macs2 callpeak -t ./peaks/${sample}.bed -g hs --nomodel --shift -37 --extsize 73  -n ${sample} --outdir ./peaks/
	wc -l 	./peaks/${sample}_peaks.narrowPeak > ./peaks/${sample}_Totalpeaks.txt

	##calculate fragment length
	samtools view ./align/${sample}.last.bam | awk '{print $9}'  > ./peaks/${sample}.last_length.txt
	conda deactivate
	source activate /cluster/home/chenglong/miniconda3/envs/R411
	file_path1=`readlink -f ./peaks/${sample}.last_length.txt`
	Rscript /cluster/home/xinglei/pipe-line/indel_length_distribution.R $file_path1 ${sample}.last_length.png
	mv ${sample}.last_length.png ./R 

	##peak annotation
	file_path2=`readlink -f ./peaks/${sample}_peaks.narrowPeak`
	Rscript /cluster/home/xinglei/pipe-line/peakanno.R $file_path2 ${sample}.peakanno_result.png ${sample}.peakanno_result.txt
	mv ${sample}.peakanno_result.png ./R 
	mv ${sample}.peakanno_result.txt ./R
	
	##GO KEGG pathway enrichment
	#cut -f 18 ./R/${sample}.peakanno_result.txt > 1.txt
	#sed -i '1d' 1.txt
	#cut -f 9 ./peaks/${sample}_peaks.narrowPeak > 2.txt
	#paste 1.txt 2.txt > enrichment1.txt
	#sort -r -n -k 2 enrichment1.txt | head -100 > ./R/${sample}_enrichment.txt
	#file_path3=`readlink -f ./R/${sample}_enrichment.txt`
	#rm 1.txt 2.txt enrichment1.txt
	#awk '$9>2{print $0}' ATAC_RPMI_4h_8448_peaks.narrowPeak > 9.txt
	#Rscript /cluster/home/xinglei/pipe-line/pathway_enrichment.R $file_path3 ${sample}_GO.png ${sample}_GO.txt ${sample}_KEGG.png ${sample}_KEGG.txt
	#mv ${sample}_GO.png ./R 
	#mv ${sample}_GO.txt ./R
	#mv ${sample}_KEGG.png ./R
	#mv ${sample}_KEGG.txt ./R	

	conda deactivate
	source activate /cluster/home/chenglong/miniconda3/envs/tag2rose	

	bamCoverage -p $thread --normalizeUsing RPKM -b ./align/${sample}.last.bam -o ./deeptools_result/${sample}.last.bw

	computeMatrix reference-point -p $thread --referencePoint TSS -b 3000 -a 3000 -R $TSS_BED -S ./deeptools_result/${sample}.last.bw --skipZeros -o ./tss/${sample}_matrix1_TSS.gz  --outFileSortedRegions ./tss/${sample}_regions1_genes.bed
	plotHeatmap -m ./tss/${sample}_matrix1_TSS.gz -out ./tss/${sample}_TSS_center.png

	cat ./align/${sample}_bowtie2.txt ./align/${sample}_mtDNA_total.txt ./align/${sample}_pbc_qc.txt ./peaks/${sample}_Totalpeaks.txt > ${sample}_Report1.txt
	
	#find motif
	#awk '{print $4"\t"$1"\t"$2"\t"$3"\t+"}' ./peaks/${sample}_summits.bed > ./motif/${sample}.homer_peaks.tmp
	#findMotifsGenome.pl ./motif/${sample}.homer_peaks.tmp hg38 ./motif/${sample}_motifDir -size 200 -len 8,10,12
done



ls ./peaks/*narrowPeak | while  read id
do
	##calculate FRiP
	echo $id >1_temp.txt
	bed=./peaks/$(basename $id "_peaks.narrowPeak").bed 
	Reads=$(bedtools intersect -a $bed -b $id | wc -l | awk '{print $1}')
	totalReads=$(wc -l $bed | awk '{print $1}')
	echo $Reads  $totalReads > 2_temp.txt
	echo '==> FRiP value:' $(bc <<< "scale=2;100*$Reads/$totalReads")'%' > 3_temp.txt
	cat 1_temp.txt 2_temp.txt 3_temp.txt > ./peaks/$(basename $id "_peaks.narrowPeak")_FRiP.txt
	cat ${basename $id "_peaks.narrowPeak"}_Report1.txt ./peaks/$(basename $id "_peaks.narrowPeak")_FRiP.txt > ${basename $id "_peaks.narrowPeak"}_Report.txt
	rm ${basename $id "_peaks.narrowPeak"}_Report1.txt 1_temp.txt 2_temp.txt 3_temp.txt
done

#ls ./peaks/*summits.bed | while  read id
#do
	##find motif
#	file=./peaks/$(basename $id )
#	sample=$(basename $id "_summits.bed")
#	echo $sample 
#	awk '{print $4"\t"$1"\t"$2"\t"$3"\t+"}' $file > ./motif/${sample}.homer_peaks.tmp
#	findMotifsGenome.pl ./motif/${sample}.homer_peaks.tmp hg38 ./motif/${sample}_motifDir -size 200 -len 8,10,12
#done


