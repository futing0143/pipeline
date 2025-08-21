cat wes1.list | while read i
do
samtools index /cluster/home/haojie/data/mi/result_wes/${i}/bwa/${i}.sorted.MarkDuplicates.bam
done 
