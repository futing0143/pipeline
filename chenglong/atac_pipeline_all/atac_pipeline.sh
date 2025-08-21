#!/bin/bash
filepath='.'
indexpath="/cluster/share/ref_genome/GRCh38.p13/index/bowtie2/GRCh38.p13.fa"
filename="filename"
thread=20

mkdir -p ${filepath}/{qc,align,peak}

cat ${filename}.txt | while read i
do
#quality control
trim_galore --phred33 -q 20 --length 20 --stringency 3 -e 0.1 --fastqc --paired -o ${filepath}/qc ${i}.R1.fastq.gz ${i}.R2.fastq.gz
fastqc -o ${filepath}/qc ${filepath}/qc/${i}*.gz

#mapping
bowtie2 -p $thread -x ${indexpath} -X 1000 -1 ${filepath}/qc/${i}.R1_val_1.fq.gz -2 ${filepath}/qc/${i}.R2_val_2.fq.gz | samtools view -F 4 -bS - > ${filepath}/align/${i}.bam 

#qc after mapping
samtools view -f 2 -q 30 -o ${filepath}/align/${i}.q30.bam ${filepath}/align/${i}.bam
samtools sort -@ $thread -o ${filepath}/align/${i}.q30.sort.bam ${filepath}/align/${i}.q30.bam
samtools flagstat ${filepath}/align/${i}.q30.sort.bam > ${filepath}/align/${i}.q30.sort.stat

gatk MarkDuplicates VERBOSITY=ERROR QUIET=true CREATE_INDEX=false REMOVE_DUPLICATES=true I=${filepath}/align/${i}.q30.sort.bam O=${filepath}/align/${i}.f2.q30.sort.rmdup.bam \
M=${filepath}/align/${i}.marked_dup.log
samtools view -h ${filepath}/align/${i}.f2.q30.sort.rmdup.bam | grep "Mt" -v | grep "Pt" -v | samtools view -bS -o ${filepath}/align/${i}.final.bam

#insert size distribution
samtools view -f 64 ${filepath}/align/${i}.final.bam | perl -ane 'print abs($F[8]);print "\n";' | sort -n > ${filepath}/align/${i}.insert_size.txt
#bam2bed
bedtools bamtobed -i ${filepath}/align/${i}.final.bam > ${filepath}/align/${i}.final.bed
samtools flagstat ${filepath}/align/${i}.final.bam > ${filepath}/align/${i}.final.stat

#peakcalling
macs2 callpeak -t ${filepath}/align/${i}.final.bed -n ${i} --outdir ${filepath}/peak/ --shift -75 --extsize 150 --nomodel -B --SPMR -g 110000000 --keep-dup all
#bedGraph2BigWig
samtools view -H ${filepath}/align/${i}.final.bam | perl -ne 'if(/SN:(\S+)\s+LN:(\d+)/){print "$1\t$2\n"}' > ${filepath}/peak/${i}_chr.size
bedSort ${filepath}/peak/${i}_treat_pileup.bdg ${filepath}/peak/${i}_treat_pileup.sort.bdg

bedClip -truncate ${filepath}/peak/${i}_treat_pileup.sort.bdg ${filepath}/peak/${i}_chr.size stdout | perl -ane 'print if($F[1] < $F[2])' > ${filepath}/peak/${i}_treat_pileup.bedgrafh

bedGraphToBigWig ${filepath}/peak/${i}_treat_pileup.bedgrafh ${filepath}/peak/${i}_chr.size ${filepath}/peak/${i}_treat_pileup.bw

done
