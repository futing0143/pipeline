#!/bin/bash
set +o posix


########Required parameter
FileName=F121
####Work Dir
faq=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/4_SciHIC_Index_Vijay/GSE184554
####Fastq_file_1
fq_r1=SRR16286650_1.fastq.gz
####Fastq_file_2
fq_r2=SRR16286650_2.fastq.gz


########Required parameter
####Barcode Dir
bc1=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/4_SciHIC_Index_Vijay/GSE184554/Code/inner_barcodes.txt
####innerrcode Dir
barcodes=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/4_SciHIC_Index_Vijay/GSE184554/Code/outer_barcodes.txt

####soild parameter
codedir=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/4_SciHIC_Index_Vijay/GSE184554/Code
bwaindex=/cluster/home/jwj/reference/mm10/bwa/mm10.fa
faDir=/cluster/home/jwj/reference/mm10/bwa/mm10.fa
genomesize=/cluster/home/jwj/reference/mm10/mm10.chrom.sizes
enzyme=dpnii



mkdir ${faq}/tmp
cd ${faq}/tmp
##Get paird fastq

fastp   --adapter_sequence AGATCGGAAGAGCGATCGG \
        --adapter_sequence_r2 AGATCGGAAGAGCGTCGTG \
        --overrepresentation_analysis \
        --correction --thread 16 \
        --html ${faq}/tmp/trimmed.fastp.html --json ${faq}/tmp/trimmed.fastp.json \
        -i ${faq}/${fq_r1} -I ${faq}/${fq_r2} \
        --out1 ${faq}/tmp/trimmed-pair1.fastq.gz --out2 ${faq}/tmp/trimmed-pair2.fastq.gz --failed_out ${faq}/tmp/fail.fastq.gz


####Get inner split pair File
python ${codedir}/inline_splitter.py trimmed-pair1.fastq.gz trimmed-pair2.fastq.gz $barcodes trimmed-pair1.fastq.split trimmed-pair2.fastq.split 2> ${FileName}.splitting_stats.html

#Run analyze_scDHC_V2design.py, which searches for the adaptor and clips it out
python ${codedir}/analyze_scDHC_V2design.py $bc1 trimmed-pair1.fastq.split trimmed-pair2.fastq.split trimmed-pair1.bc_clipped trimmed-pair2.bc_clipped > ${FileName}.read_barcode.index
awk -F'\t' '{print $1 "\t"  $3 "_" $4}' ${FileName}.read_barcode.index > ${FileName}.index


#Align reads to combo-reference using bowtie2
bwa mem ${bwaindex} -t 112 trimmed-pair1.bc_clipped trimmed-pair2.bc_clipped | samtools view -@ 10 -bS - > ${FileName}.bam

####Generate pairs
pairtools parse ${FileName}.bam -c ${genomesize} \
  --drop-sam --drop-seq --output-stats ${FileName}.stats \
  --assembly mm10 --no-flip \
  --add-columns mapq \
  --walks-policy all \
  -o ${FileName}.pairs.gz




#Generate restriction Site
python ${codedir}/digest_genome.py ${faDir} -r ${enzyme} -o Speces_dpnii_restrect.bed

###Calculate restricted pairs
pairtools restrict -f Speces_dpnii_restrect.bed ${FileName}.pairs.gz -o ${FileName}.restricted.pairs.gz

#QC select
pairtools select "mapq1>=30 and mapq2>=30" ${FileName}.restricted.pairs.gz -o ${FileName}.filted.pairs.gz

#Sort pairs
pairtools sort --nproc 10 ${FileName}.filted.pairs.gz -o ${FileName}.sorted.pairs.gz


###Generate 
mkdir ../Result
mkdir ../Result/SCPair
python ${codedir}/Generate_sciHIC_SCpairs.py ${FileName}.restricted.pairs.gz ${FileName}.index ${faq}/Result/SCPair


#dedup
pairtools dedup \
    --max-mismatch 3 \
    --mark-dups \
    --output >( pairtools split --output-pairs ${FileName}.nodups.pairs.gz --output-sam ${FileName}.nodups.bam ) \
    --output-unmapped >( pairtools split --output-pairs ${FileName}.unmapped.pairs.gz --output-sam ${FileName}.unmapped.bam ) \
    --output-dups >( pairtools split --output-pairs ${FileName}.dups.pairs.gz --output-sam ${FileName}.dups.bam ) \
    --output-stats ${FileName}.dedup.stats \
    ${FileName}.sorted.pairs.gz



###
gunzip ${FileName}.nodups.pairs.gz
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 ${genomesize}:10000 ${FileName}.nodups.pairs ${FileName}.10000.cool

hicCorrectMatrix correct --matrix  ${FileName}.10000.cool  --correctionMethod ICE --outFileName  ${FileName}.10000.ICE.cool --filterThreshold -1.5 5.0 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chrX 

cooler zoomify ${FileName}.10000.ICE.cool -r 10000,50000,100000,500000 -o ${FileName}.mcool