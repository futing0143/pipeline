####Generate pairs
pairtools parse ${FileName}.bam -c ${genomesize} \
  --drop-sam --drop-seq --output-stats ${FileName}.stats \
  --assembly hg38 --no-flip \
  --add-columns mapq \
  --walks-policy all \
  -o ${FileName}.pairs.gz


#Generate restriction Site
python ${codedir}/digest_genome.py ${faDir} -r ${enzyme} -o Speces_${enzyme}_restrect.bed

###Calculate restricted pairs
pairtools restrict -f Speces_${enzyme}_restrect.bed ${FileName}.pairs.gz -o ${FileName}.restricted.pairs.gz


#QC select
pairtools select "mapq1>=30 and mapq2>=30" ${FileName}.restricted.pairs.gz -o ${FileName}.filted.pairs.gz


####################unvaild
#Sort pairs
pairtools sort --nproc 32 ${FileName}.filted.pairs.gz -o ${FileName}.sorted.pairs.gz

#dedup
pairtools dedup \
    --max-mismatch 3 \
    --mark-dups \
    --output >( pairtools split --output-pairs ${FileName}.nodups.pairs.gz --output-sam ${FileName}.nodups.bam ) \
    --output-unmapped >( pairtools split --output-pairs ${FileName}.unmapped.pairs.gz --output-sam ${FileName}.unmapped.bam ) \
    --output-dups >( pairtools split --output-pairs ${FileName}.dups.pairs.gz --output-sam ${FileName}.dups.bam) \
    --output-stats ${FileName}.dedup.stats \
    ${FileName}.sorted.pairs.gz


###
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 ${genomesize}:10000 ${FileName}.nodups.pairs.gz ${FileName}.10000.cool

cooler zoomify ${FileName}.${resoluation}.KR.cool -r 10000,50000,100000,500000 -o ${FileName}.mcool