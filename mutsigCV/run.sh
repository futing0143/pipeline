#!/bin/bash
module load MutSigCV/1.41
module load matlabMCR/2016a

maf=$1
resultname=$2

run_MutSigCV.sh /cluster/apps/matlabMCR-2016a/v901 \
	${maf} \
	/cluster/pipeline/mutsigCV/exome_full192.coverage.txt \
	/cluster/pipeline/mutsigCV/gene.covariates.txt \
	${resultname} \
	/cluster/pipeline/mutsigCV/mutation_type_dictionary_file.txt \
	/cluster/pipeline/mutsigCV/chr_files_hg38.txt

module unload MutSigCV/1.41
module unload matlabMCR/2016a

### Usage: sh /cluster/pipeline/mutsigCV/run.sh your_maffile_path your_result_name 
### example: sh run.sh LUSC.maf test
### LUSC.MutSigCV.input.data.v1.0.zip is demo 
### build on 2022/06/16 WangHJ
