#!/bin/bash

##usage: sh /cluster/home/chenglong/pipeline_suc/motif_find/motif_find.sh ${input_peak} [normal,summit] ${thread} ${prefix}
##you can choose macs2out narrowPeak as input, or summits expand 100bp to the left and 100bp to the right as input.

source activate /cluster/home/chenglong/miniconda3/envs/tag2rose

homer_hg38_ref="/cluster/home/chenglong/homer/data/genomes/hg38"
input_peak=$1
input_flag=$2
thread=$3
prefix=$4

mkdir ${prefix}_motif

if [ ${input_flag} == "summit" ];then
	awk -v OFS="\t" '{print $1,$2-100,$2+100}' ${input_peak} > ./${prefix}_motif/${prefix}_expand200bp.bed
	input_peak="./${prefix}_motif/${prefix}_expand200bp.bed"
fi

#1.findMotifsGenome.pl
#Program will find de novo and known motifs in regions in the genome
#-bg can add the other peak file as background to find single combine TF.
findMotifsGenome.pl ${input_peak} ${homer_hg38_ref} ./${prefix}_motif -size 200 -p ${thread}


#2.findMotifs.pl
#Program will find de novo and known motifs in a gene list


#3.scanMotifGenomeWide.pl
#Program will find given motifs distribution in the genome
