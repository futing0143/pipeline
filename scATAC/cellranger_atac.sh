#!/bin/bash

db=/cluster/home/futing/ref_genome/ATAC/refdata-cellranger-arc-GRCh38-2020-A-2.0.0
ls $db 
fq_dir=/cluster/home/futing/Project/E-P/K562_scATAC/S3
cd $1
cellranger-atac count --id=$1 --localcores=20 --reference=$db --fastqs=$fq_dir --sample=$1