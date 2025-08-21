cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}')
normal=$(echo ${i}|awk '{print $1}')
tumor=$(echo ${i}|awk '{print $2}')
mkdir $name
gatk --java-options "-Xmx200G -Djava.io.tmpdir=./" Mutect2 \
	-R /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta \
	-I ${normal}/bwa/${normal}.sorted.MarkDuplicates.BQSR.bam -normal $normal \
	-I ${tumor}/bwa/${tumor}.sorted.MarkDuplicates.BQSR.bam -tumor $tumor \
	-O ${name}/${name}.mutect2.vcf \
	-L /cluster/home/haojie/data/mi/result_wes/hg38.exon.interval_list \
	--germline-resource /cluster/home/haojie/hg38/af-only-gnomad.hg38.biallelic.vcf.gz \
	--f1r2-tar-gz ${name}/${name}.tar.gz \
	-pon pon/pon.vcf.gz \
	-bamout ${name}/${name}.tumor.normal.m2.bam
done
