cat wes1.list | while read i
do
nohup bedtools bamtobed -i ${i}/bwa/${i}.sorted.MarkDuplicates.bam > ${i}/bwa/${i}.sorted.MarkDuplicates.bed & 
done 
