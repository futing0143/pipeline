#!/bin/bash
#source ~/../haojie/miniconda3/etc/profile.d/conda.sh
#conda activate cnvkit
#https://cnvkit.readthedocs.io/en/stable/pipeline.html
#wget http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz ./
#cnvkit.py access /cluster/home/jialu/4DN_iPSc/pipeline/ref/hg38/hg38.fa -s 5000 -o access-5kb.hg38.bed
#wget https://github.com/etal/cnvkit/blob/master/data/access-5k-mappable.hg19.bed and liftover
#cnvkit.py access /cluster/home/jialu/4DN_iPSc/pipeline/ref/hg38/hg38.fa -o access-hg38.bed
# cat mutect.list | while read i
# do
# normal=$(echo ${i}|awk '{print $1}')
# tumor=$(echo ${i}|awk '{print $2}')
# cnvkit.py batch *T*.sorted.MarkDuplicates.BQSR.bam \
#  --normal *B*.sorted.MarkDuplicates.BQSR.bam \
#  --annotate /cluster/home/jialu/wes_data_0705/WES/LCOC/refFlat.txt \
#  --fasta /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
#  --output-reference cnvkit/my_reference.cnn \
#  --output-dir cnvkit/ \
#  --targets /cluster/home/jialu/wes_data_0705/WES/S07604514_hs_hg38/S07604514_Covered.ajl_col3_clean.bed \
#  --access access-hg38.bed \
#  --diagram \
#  --scatter
# done

# annotate_file="/cluster/home/jialu/wes_data_0705/WES/LCOC/refFlat.txt"
# fasta_file="/cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta"
# output_reference="cnvkit/my_reference.cnn"
# output_dir="cnvkit/"
# targets_file="/cluster/home/jialu/wes_data_0705/WES/S07604514_hs_hg38/S07604514_Covered.ajl_col3_clean.bed"
# access_file="access-hg38.bed"

# 使用 find 命令获取匹配模式的文件，并执行 cnvkit.py 命令进行处理
normal=($(awk -F' ' '{print $1}' mutect.list))
tumor=($(awk -F' ' '{print $2}' mutect.list))

tumor_args=()
normal_args=()

for tumor in "${tumor[@]}"; do
    tumor_args+=("${tumor}/bwa/${tumor}.sorted.MarkDuplicates.BQSR.bam")
done
for normal in "${normal[@]}"; do
    normal_args+=("${normal}/bwa/${normal}.sorted.MarkDuplicates.BQSR.bam")
done
echo ${normal_args[@]}
echo ${tumor_args[@]}
cnvkit.py batch "${tumor_args[@]}" \
 --normal "${normal_args[@]}" \
 --annotate /cluster/home/jialu/wes_data_0705/WES/LCOC/refFlat.txt \
 --fasta /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
 --output-reference cnvkit/my_reference.cnn \
 --output-dir cnvkit/ \
 --targets /cluster/home/jialu/wes_data_0705/WES/S07604514_hs_hg38/S07604514_Covered.ajl_col3_clean.bed \
 --access /cluster/home/jialu/wes_data_0705/HGSOC/WES/access-hg38.bed \
 --diagram --scatter
#cat mutect.list | while read name
#do
#cnvkit.py call cnvkit/${name}.sorted.MarkDuplicates.BQSR.cns -o cnvkit/${name}.call.cns
#done

#cnvkit.py heatmap cnvkit/*.call.cns -o cnvkit/heatmap.pdf


