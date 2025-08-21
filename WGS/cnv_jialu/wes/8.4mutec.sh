cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}')
gatk --java-options "-Xmx200G -Djava.io.tmpdir=./" FilterMutectCalls -R /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta -V ${name}/${name}.mutect2.vcf --contamination-table ${name}/${name}.calculatecontamination.table --stats ${name}/${name}.mutect2.vcf.stats --tumor-segmentation ${name}/${name}.segments.table --ob-priors ${name}/${name}.read.orientation.model.tar.gz -O ${name}/${name}.mutect2.filter.vcf
done
