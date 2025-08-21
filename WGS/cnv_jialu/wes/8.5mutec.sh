cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}')
grep "#" ${name}/${name}.mutect2.filter.vcf > $name/tmp.vcf
grep -v "##" ${name}/${name}.mutect2.filter.vcf | awk -F " " '{if($7~/^PASS/) print $0}'  > ${name}/tmp2.vcf
cat $name/tmp.vcf ${name}/tmp2.vcf > ${name}/${name}.mutec2.filter.pass.vcf
rm $name/tmp.vcf
rm ${name}/tmp2.vcf
done
