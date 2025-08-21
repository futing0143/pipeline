#!/bin/bash
##$1=gdc_manifest*.txt;$2=gdc_sample_sheet*.tsv;$3=prefix
mkdir ./all_samples
gdc-client download -m $1
folder_num=`ls -l | grep ^d | wc -l`
needdownload_num=`cat $2 | wc -l`

while [ $folder_num -ne $needdownload_num ]
do
	echo "download failed in some samples"
	echo $((folder_num-1)) : $((needdownload_num-1))
	ls -lh | awk '{print $9}' | grep -v all_samples > downloaded_file.txt
	grep -w -v -f downloaded_file.txt $1 > manifest_DIY2.txt
	gdc-client download -m manifest_DIY2.txt
	
	folder_num=`ls -l | grep ^d | wc -l`
	needdownload_num=`cat $2 | wc -l`
done


cat $2 | grep TCGA | awk -v OFS="\t" '{print $1,$2,$10}' > $3_sample2id.txt
sample_num=`grep TCGA $3_sample2id.txt | wc -l`
trans_suc_num=`cat $3_sample2id.txt | wc -l`

if [ $sample_num -ne $trans_suc_num ]
then
	echo "wrong in generating $3_sample2id.txt"
	echo $sample_num : $trans_suc_num
	exit 1
else
	cat $3_sample2id.txt | while read line
	do
		arr=($line)
		folder=${arr[0]}
		filename=${arr[1]}
		submitterid=${arr[2]}
		gunzip -c ./${folder}/${filename} > ./all_samples/${submitterid}.count
	done
	perl /cluster/home/chenglong/pipeline_suc/TCGA2matrix_all/merged_count.pl ./all_samples/ > RNA_rawcount_matrix.txt
	perl /cluster/home/chenglong/pipeline_suc/TCGA2matrix_all/Gene.Symbol.pl
	mv RNA_rawcount_matrix.txt $3_rawcount_matrix.txt
	mv symbol.txt $3_rawcount_matrix_symbol.txt
fi
