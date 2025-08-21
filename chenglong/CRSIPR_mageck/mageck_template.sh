#!/bin/bash

source activate /cluster/home/chenglong/miniconda3/envs/mageck

##mageck count:
	##PE:
mageck count -l ../h3_design_addgene.txt -n H3_count --sample-label H3_count --fastq ../H3_L3_J9028.R1.fastq.gz --fastq-2 ../H3_L3_J9028.R2.fastq.gz
	##SE:
mageck count -l library.csv -n prefix --sample-label colname --fastq xx.fastq.gz
#multi:
	##PE
mageck count -l library.csv -n prefix --sample-label sample_1_name,sample_2_name --fastq xx_sample1_R1.fastq.gz xx_sample2_R1.fastq.gz --fastq-2 xx_sample1_R2.fastq.gz xx_sample2_R2.fastq.gz
	##SE
mageck count -l library.csv -n prefix --sample-label sample_1_name,sample_2_name --fastq xx_sample1_rep1.fastq.gz,xx_sample1_rep2.fastq.gz xx_sample2_rep1.fastq.gz,xx_sample2_rep2.fastq.gz

#RRA
mageck test -k all.count.txt -t colname -c colname2 -n prefix --remove-zero both --remove-zero-threshold 0 \
	--control-sgrna ~/pipeline_suc/CRSIPR_mageck/ctrl_sgrna_name.txt --norm-method control --pdf-report 

#MLE
mageck mle --count-table all.count.txt --design-matrix designmatrix.txt --control-sgrna ~/pipeline_suc/CRSIPR_mageck/ctrl_sgrna_name.txt \
	--output-prefix feixiang --norm-method control
