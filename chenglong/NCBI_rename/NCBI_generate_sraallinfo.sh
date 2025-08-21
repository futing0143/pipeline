#!/bin/bash
dos2unix SraRunInfo.csv
dos2unix sra_result.csv
grep -v ^$ SraRunInfo.csv | awk -F "," '{if(NR>1){print $1,$10,$11}}' | sort -k 3 > temp_1.txt
grep -v ^$ sra_result.csv | awk -F "," '{if(NR>1){print $1,$2}}' | sed 's/"//g' | sort -k 1  > temp_2.txt
paste temp_1.txt temp_2.txt > sra_allinfo.txt
rm temp_1.txt
rm temp_2.txt
