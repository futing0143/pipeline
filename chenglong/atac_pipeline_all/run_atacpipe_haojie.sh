#!/bin/bash
#SBATCH -J ATAC
#SBATCH -N 1
#SBATCH --output=log.out
#SBATCH --error=log.err
#SBATCH --mail-type=all
#SBATCH --mail-user=1048925919@qq.com
#SBATCH --cpus-per-task=20
ulimit -s unlimited
ulimit -l unlimited

sh /cluster/pipeline/esATAC/readme.sh *1.fastq.gz *2.fastq.gz 20
