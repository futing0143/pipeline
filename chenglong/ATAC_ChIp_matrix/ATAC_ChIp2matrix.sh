# run for every sample
cat A_summits.bed | awk -v OFS="\t" '{print $1,$2-250,$3+250}' > A_summits_500bp.bed
# merge summit_500bp file
cat A_summits_500bp.bed B_summits_500bp.bed... | awk '{if($2<0){print $1 "\t" 0 "\t" $3} else {print $0}}' | sortBed -i - | bedtools merge -i - > atlas.bed

source activate ~/miniconda3/envs/tag2rose

# replace it to your file name
multiBamSummary BED-file --BED atlas.bed --bamfiles ${bamfile}*sort.bam -o ATAC_atlas.npz --outRawCounts ATAC_atlas.txt
