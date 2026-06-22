#!/bin/sh

SAMPLE=$1
cd $SAMPLE

#samtools index $SAMPLE'.to_maxi.sorted.bam'

# First mosdepth
#mosdepth -n -Q 20 -i 2 $SAMPLE'.to_maxi.coverage' $SAMPLE'.to_maxi.sorted.bam'
#mosdepth -n -Q 20 -i 2 $SAMPLE'.coverage' $SAMPLE'.sorted.bam'

#Then extract calculations
MAXI_FILE=$1'.to_maxi.coverage.mosdepth.summary.txt'
MINI_FILE=$1'.coverage.mosdepth.summary.txt'
OUT_FILE=$1'.mO_copynumber'

maxi=$(grep 'MK584625.1' $MAXI_FILE | awk '{$4 = $4 / 30; print $4}')
egrep 'BSF|PCF' $MINI_FILE | awk '{$4 = $4 / '$maxi'; print $1, $4}' > $OUT_FILE


