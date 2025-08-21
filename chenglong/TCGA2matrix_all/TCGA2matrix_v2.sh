#!/bin/bash
##Usage: sh /cluster/home/chenglong/pipeline_suc/TCGA2matrix_all/TCGA2matrix_v2.sh ${manifest} ${sample_sheet} ${prefix} ${tag}
#tag:fill in "RNA" will trans ENSEMBLE id to symbol.

manifest=$1
sample_sheet=$2
prefix=$3
tag=$4

mkdir ./all_samples
gdc-client download -m ${manifest}
folder_num=`ls -l | grep ^d | wc -l`
needdownload_num=`cat ${sample_sheet} | wc -l`

while [ $folder_num -ne $needdownload_num ]
do
	echo "download failed in some samples"
	echo $((folder_num-1)) : $((needdownload_num-1))
	ls -lh | awk '{print $9}' | grep -v all_samples > downloaded_file.txt
	grep -w -v -f downloaded_file.txt $1 > manifest_DIY2.txt
	gdc-client download -m manifest_DIY2.txt
	
	folder_num=`ls -l | grep ^d | wc -l`
	needdownload_num=`cat ${sample_sheet} | wc -l`
done


cat ${sample_sheet} | grep TCGA | awk -v OFS="\t" '{print $1,$2,$10}' > ${prefix}_sample2id.txt
sample_num=`grep TCGA ${prefix}_sample2id.txt | wc -l`
trans_suc_num=`cat ${prefix}_sample2id.txt | wc -l`

if [ $sample_num -ne $trans_suc_num ]
then
	echo "wrong in generating ${prefix}_sample2id.txt"
	echo $sample_num : $trans_suc_num
	exit 1
else
	cat ${prefix}_sample2id.txt | while read line
	do
		arr=($line)
		folder=${arr[0]}
		filename=${arr[1]}
		submitterid=${arr[2]}
		gunzip -c ./${folder}/${filename} > ./all_samples/${submitterid}.count
	done
	perl /cluster/home/chenglong/pipeline_suc/TCGA2matrix_all/merged_count.pl ./all_samples/ > ${prefix}_rawcount_matrix.txt
	if [ ${tag} == "RNA" ]
	then
		perl /cluster/home/chenglong/pipeline_suc/TCGA2matrix_all/Gene.Symbol.pl
		mv symbol.txt ${prefix}_rawcount_matrix_symbol.txt
	fi
fi
