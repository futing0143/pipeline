#!/bin/bash

mkdir ./atac_all_result

for i in `ls -lh | grep ^d | grep -v "atac_all_result" | awk '{print $9}'`
do
	mkdir ./atac_all_result/${i}
	cp ${i}/esATAC-pipeline/report/peak.bed ./atac_all_result/${i}
	cp ${i}/esATAC-pipeline/pipe/*22*/*html ./atac_all_result/${i}
	cp ${i}/esATAC-pipeline/pipe/*08*/*bw ./atac_all_result/${i}
done
