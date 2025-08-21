#!/bin/bash

manorm --p1 ../../Sample_R22013069-DMSO-DMSO/macs2/R22013069-DMSO-DMSO_combined_peaks_narrowPeak.bed \
 --p2 ../../Sample_R22013070-JQ1-JQ1/macs2/R22013070-JQ1-JQ1_combined_peaks_narrowPeak.bed \
 --pf bed \
 --r1 ../../Sample_R22013069-DMSO-DMSO/bam_files/R22013069-DMSO-DMSO_combined.rmdup_sorted.bam \
 --r2 ../../Sample_R22013070-JQ1-JQ1/bam_files/R22013070-JQ1-JQ1_combined.rmdup_sorted.bam \
 --rf bam --pe -o ./

#--rf can use sam/bed/bedpe/bam as input.
