#!/bin/bash

source activate ~/miniconda3/envs/tag2rose

TSS_BED="/cluster/home/chenglong/reference/pcg_gene_tss_v38.bed"

label=$1
compare_1_1=$2
compare_1_2=$3
compare_2_1=$4
compare_2_2=$5

computeMatrix reference-point -p 50 --referencePoint TSS -b 3000 -a 3000 -R $TSS_BED \
 -S ../*${compare_1_1}/bigwig/*bw ../*${compare_1_2}/bigwig/*bw ../*${compare_2_1}/bigwig/*bw ../*${compare_2_2}/bigwig/*bw \
 --skipZeros -out ./${label}_TSS.gz

plotHeatmap -m ./${label}_TSS.gz --samplesLabel ${compare_1_1} ${compare_1_2} ${compare_2_1} ${compare_2_2} -T ${label} \
 --legendLocation none --colorMap RdBu -out ./${label}_TSS.png 

