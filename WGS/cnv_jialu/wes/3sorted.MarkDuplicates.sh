cat wes1.list | while read i
do
nohup samtools index ${i}/bwa/${i}.sorted.MarkDuplicates.bam & 
done 
