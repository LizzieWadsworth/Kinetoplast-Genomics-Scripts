#!/bin/bash

assembly=$1 
path_to_paired_end_input=$2
path_to_output=$3 

#echo $1
#echo $2_1.fq.gz $2_2.fq.gz
#echo $3.bwa.log $3.sorted.bam $3.samtools.log


bwa index $1 2> $1.index.log
bwa mem -k 30 -M $1 $2_1.fq.gz $2_2.fq.gz 2> $3.bwa.log | samtools sort -O BAM -o $3.sorted.bam - 2> $3.samtools.log 
samtools index $3.sorted.bam
readstats_from_bam.py $3.sorted.bam > $3.readstats.log 2>&1

