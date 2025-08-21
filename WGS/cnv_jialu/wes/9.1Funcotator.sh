cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}')
normal=$(echo ${i}|awk '{print $1}')
tumor=$(echo ${i}|awk '{print $2}')
gatk --java-options "-Xmx200G -Djava.io.tmpdir=./" Funcotator -R /cluster/home/haojie/hg38/Homo_sapiens_assembly38.fasta -V $name/$name.mutect2.filter.vcf -O $name/$name.annotation.maf --data-sources-path /cluster/home/haojie/referencedata/funcotator/funcotator_dataSources.v1.7.20200521g --output-file-format MAF --ref-version hg38 1>/cluster/home/haojie/data/mi/result_wes/$name/funcotator.log 2>&1 
done
