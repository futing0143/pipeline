#!/bin/bash

##usage:
##sh ~/pipeline_suc/WGSwithpy_all/WGSwithpy_v2.sh {[hg38(default)/hg19] [WGS(d)/other] [50(d)/...]}

#optional parameters
genome_ver=${1:-hg38}
sequence_method=${2:-WGS}
thread=${3:-50}

#necessary parameters
main_chr_list_path="/cluster/home/chenglong/reference/chr_22XY.txt"

if [ ${genome_ver} == "hg38" ];then
	indexpath="/cluster/share/ref_genome/hg38/index/bwa/hg38"
else
	indexpath="/cluster/home/chenglong/reference/bwa_hg19_index/hg19"
fi

filename="filename"

#preparation
mkdir -p ./{bam_file,py_out}
rename _R1 .R1 *fastq.gz
rename _R2 .R2 *fastq.gz
ls *.R1.fastq.gz | cut -d"." -f1 > filename.txt

#main progress
cat ${filename}.txt | while read i
do
        ##mapping
	bwa mem -t ${thread} ${indexpath} ${i}.R1.fastq.gz ${i}.R2.fastq.gz > ./bam_file/${i}_ask.sam
	
	##delete not main chromosomes
	head -n 300 ./bam_file/${i}_ask.sam | grep ^@SQ | tr ":" "\t" | cut -f3 | grep -v -w -f ${main_chr_list_path} > ./bam_file/${i}_del_chr.txt
        grep -v -f ./bam_file/${i}_del_chr.txt ./bam_file/${i}_ask.sam | samtools view -Shb - > ./bam_file/${i}_unsorted.bam
	
	##output processed bam
	samtools fixmate --threads ${thread} -m ./bam_file/${i}_unsorted.bam - \
        |samtools sort --threads ${thread} -T ./ - \
        |samtools markdup --threads ${thread} -T ./ -S -s - ./bam_file/${i}.bam
        samtools index ./bam_file/${i}.bam
	
	##run ask program
	source activate /cluster/home/chenglong/miniconda3/envs/ask
	if [ ${sequence_method} == "WGS" ];then
		python ~/ask-main/ask/ask_cmd.py -i ./bam_file/${i}.bam -o ./py_out/${i} -g ${genome_ver}
	elif [ ${sequence_method} == "other" ];then
		python ~/ask-main/ask/ask_cmd.py -i ./bam_file/${i}.bam -o ./py_out/${i} -g ${genome_ver} -d bias
	fi
	conda deactivate
done

