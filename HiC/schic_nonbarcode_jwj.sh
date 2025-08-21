#!/bin/bash
set +o posix


########Required parameter
FileName=sciHIC_NoIndex_test
####Work Dir
faq=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/0_singlecellHIC_Takashi_2013
####Fastq_file_1
fq_r1=SRR921528_1.fastq.gz
####Fastq_file_2
fq_r2=SRR921528_2.fastq.gz


####soild parameter
codedir=/cluster/home/jwj/Project/scHIC_pipeline/3_Pipeline_summary/0_singlecellHIC_Takashi_2013/Code
bwaindex=/cluster/home/jwj/reference/hg38/bwa/hg38.fa
faDir=/cluster/home/jwj/reference/hg38/bwa/hg38.fa
genomesize=/cluster/home/jwj/reference/hg38/bwa/hg38.chrom.sizes
resoluation=10000
enzyme=bglii

cd ${faq}
mkdir ${faq}/tmp
cd ${faq}/tmp
###Get paird fastq

fastp   --overrepresentation_analysis \
        --correction --thread 16 \
        --html ${faq}/tmp/trimmed.fastp.html --json ${faq}/tmp/trimmed.fastp.json \
        -i ${faq}/${fq_r1} -I ${faq}/${fq_r2} \
        --out1 ${faq}/tmp/trimmed-pair1.fastq.gz --out2 ${faq}/tmp/trimmed-pair2.fastq.gz \
		--failed_out ${faq}/tmp/fail.fastq.gz


#Align reads to combo-reference using bowtie2
bwa mem -SPu  ${bwaindex} -t 96 trimmed-pair1.fastq.gz trimmed-pair2.fastq.gz | samtools view -bS -@ 5 - > ${FileName}.bam


####Generate pairs
pairtools parse ${FileName}.bam -c ${genomesize} \
  --drop-sam --drop-seq --output-stats ${FileName}.stats \
  --assembly hg38 --no-flip \
  --add-columns mapq \
  --walks-policy all \
  -o ${FileName}.pairs.gz


#Generate restriction Site
python ${codedir}/digest_genome.py ${faDir} -r ${enzyme} -o Speces_${enzyme}_restrect.bed

###Calculate restricted pairs
pairtools restrict -f Speces_${enzyme}_restrect.bed ${FileName}.pairs.gz -o ${FileName}.restricted.pairs.gz


#QC select
pairtools select "mapq1>=30 and mapq2>=30" ${FileName}.restricted.pairs.gz -o ${FileName}.filted.pairs.gz


####################unvaild
#Sort pairs
pairtools sort --nproc 32 ${FileName}.filted.pairs.gz -o ${FileName}.sorted.pairs.gz

#dedup
pairtools dedup \
    --max-mismatch 3 \
    --mark-dups \
    --output >( pairtools split --output-pairs ${FileName}.nodups.pairs.gz --output-sam ${FileName}.nodups.bam ) \
    --output-unmapped >( pairtools split --output-pairs ${FileName}.unmapped.pairs.gz --output-sam ${FileName}.unmapped.bam ) \
    --output-dups >( pairtools split --output-pairs ${FileName}.dups.pairs.gz --output-sam ${FileName}.dups.bam) \
    --output-stats ${FileName}.dedup.stats \
    ${FileName}.sorted.pairs.gz


###
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 ${genomesize}:10000 ${FileName}.nodups.pairs.gz ${FileName}.10000.cool

hicCorrectMatrix correct --matrix  ${FileName}.${resoluation}.cool  --correctionMethod KR --outFileName  ${FileName}.${resoluation}.KR.cool --filterThreshold -1.5 5.0 --chromosomes chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chrX 

cooler zoomify ${FileName}.${resoluation}.KR.cool -r 10000,50000,100000,500000 -o ${FileName}.mcool