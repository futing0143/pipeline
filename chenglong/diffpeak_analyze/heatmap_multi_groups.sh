#!/bin/bash

##usage: sh /cluster/home/chenglong/pipeline_suc/diffpeak_analyze/heatmap_multi_groups.sh $1 $2 $3 $4 $5 $6 [3,2]
source activate ~/miniconda3/envs/tag2rose

compare_label=$1 #It will also become plot title.
sample_label_1=$2
sample_label_2=$3
manorm_diff_path=$4
compare_1_bw=$5
compare_2_bw=$6
compare_flag=$7

if [ ${compare_flag} == "3" ];then
	computeMatrix scale-regions -p 50 -b 1000 -a 1000 \
	-R ${manorm_diff_path}/output_filters/*M_above_1.0* ${manorm_diff_path}/output_filters/*M_below_-1.0* ${manorm_diff_path}/output_filters/*unbiased* \
	-S ${compare_1_bw} ${compare_2_bw} \
	--skipZeros -out ./${compare_label}.3_groups_matrix.gz
	plotHeatmap -m ./${compare_label}.3_groups_matrix.gz --samplesLabel ${sample_label_1} ${sample_label_2} -T ${compare_label} \
	-z up down unchanged \
	--legendLocation none --colorMap RdBu -out ./${compare_label}_3_groups.png
elif [ ${compare_flag} == "2" ];then
	computeMatrix scale-regions -p 50 -b 1000 -a 1000 \
        -R ${manorm_diff_path}/output_filters/*M_above_1.0* ${manorm_diff_path}/output_filters/*M_below_-1.0* \
        -S ${compare_1_bw} ${compare_2_bw} \
        --skipZeros -out ./${compare_label}.2_groups_matrix.gz
	plotHeatmap -m ./${compare_label}.2_groups_matrix.gz --samplesLabel ${sample_label_1} ${sample_label_2} -T ${compare_label} \
	-z up down \
	--legendLocation none --colorMap RdBu -out ./${compare_label}_2_groups.png
fi

