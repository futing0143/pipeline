#!/bin/bash

##usage: sh /cluster/home/chenglong/pipeline_suc/NCBI_rename/NCBI_rename_v2.sh {SraRunInfo.csv(d) sra_result.csv(d)}

SraRunInfo=${1:-SraRunInfo.csv}
sra_result=${2:-sra_result.csv}

dos2unix $SraRunInfo
dos2unix $sra_result

grep -v ^$ $SraRunInfo | awk -F "," '{if(NR>1){print $1,$10,$11}}' | sort -k 3 > temp_1.txt

grep -v ^$ $sra_result | awk -F "," '{if(NR>1){print $1,$2}}' | sed 's/"//g' | sort -k 1  > temp_2.txt

paste temp_1.txt temp_2.txt > sra_allinfo.txt
rm temp_1.txt
rm temp_2.txt


awk '{print $2}' sra_allinfo.txt > link.txt
wget -c -i link.txt
need_down=`cat sra_allinfo.txt | wc -l`
actu_down=`ls -lh SRR* | wc -l`
echo -e "need_down:${need_down}\nactu_down:${actu_down}" > download_info.txt



cat sra_allinfo.txt | while read line
do
	arr=(${line})
	SRR=${arr[0]}
	SRX_1=${arr[2]}
	SRX_2=${arr[3]}
	label=`echo ${arr[5]} | sed 's/;//g'` #It needs to adapt to your file strings.
	fastq-dump --gzip --split-3 ${SRR}*
	#if [ $SRX_1 == $SRX_2 ]
	#then
	#	rename $SRR $label ${SRR}*fastq.gz
	#fi
done

#rename .1_ .R *fastq.gz
