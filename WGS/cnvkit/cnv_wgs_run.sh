#!/bin/bash
conda activate /cluster/home/haojie/miniconda3/envs/cnvkit

normal=$1
tumor=$2

cnvkit.py batch ${tumor}.bam \
	--normal ${normal}.bam \
	--annotate /cluster/home/haojie/referencedata/cnvkit/refFlat.txt \
	--fasta /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
	--output-reference ${normal}.ref.cnn \
	--output-dir ./ \
	 -m wgs -p 20

cnvkit.py diagram -s ${tumor}.cn{s,r} -o ${tumor}.diagram.pdf
cnvkit.py heatmap *.cns -o ${tumor}.heatmap.pdf
cnvkit.py scatter Sample.cnr -s ${tumor}.cn{s,r} -o ${tumor}.scatter.pdf
