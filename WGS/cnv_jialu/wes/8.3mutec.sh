cat mutec.list | while read i
do
name=$(echo ${i}|awk '{print $3}') 
nohup gatk --java-options "-Xmx200G -Djava.io.tmpdir=./" CalculateContamination -I $name/$name.tumor.pileups.table -segments $name/$name.segments.table -matched $name/$name.normal.pileups.table -O $name/$name.calculatecontamination.table &

gatk --java-options "-Xmx200G -Djava.io.tmpdir=./" LearnReadOrientationModel \
       -I ${name}/${name}.tar.gz \
       -O ${name}/${name}.read.orientation.model.tar.gz
done
