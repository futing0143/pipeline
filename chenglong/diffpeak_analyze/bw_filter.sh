#!/bin/bash

#usage: sh /cluster/home/chenglong/pipeline_suc/diffpeak_analyze/bw_filter.sh input_bw_path

input_bw=$1
bw_name=`basename ${input_bw}`
chrom_size_path="/cluster/share/ref_genome/hg38/assembly/hg38.chrom.sizes"


bigWigToWig ${input_bw} ./temp1.wig

grep -w -f ~/reference/chr_22XY.txt temp1.wig | grep -v ^# > temp2.bedgraph

bedGraphToBigWig temp2.bedgraph ${chrom_size_path} ${bw_name%%.*}_filter.bw

rm temp1.wig
rm temp2.bedgraph

