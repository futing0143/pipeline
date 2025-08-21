cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}')
normal=$(echo ${i}|awk '{print $1}')
tumor=$(echo ${i}|awk '{print $2}') 
gatk --java-options "-Xmx200G -Djava.io.tmpdir=$name" GetPileupSummaries -R /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
	-L /cluster/home/haojie/referencedata/mutec2/somatic-hg38_small_exac_common_3.hg38.vcf.gz \
	-V /cluster/home/haojie/referencedata/mutec2/somatic-hg38_small_exac_common_3.hg38.vcf.gz \
	-I $normal/bwa/$normal.sorted.MarkDuplicates.BQSR.bam \
	-O $name/$name.normal.pileups.table

gatk --java-options "-Xmx200G -Djava.io.tmpdir=$name" GetPileupSummaries -R /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
	-L /cluster/home/haojie/referencedata/mutec2/somatic-hg38_small_exac_common_3.hg38.vcf.gz \
	-V /cluster/home/haojie/referencedata/mutec2/somatic-hg38_small_exac_common_3.hg38.vcf.gz \
	-I $tumor/bwa/$tumor.sorted.MarkDuplicates.BQSR.bam \
	-O $name/$name.tumor.pileups.table
done
