#!/bin/sh

SAMPLE=$1

# First mosdepth
mosdepth -n -Q 20 -i 2 $SAMPLE'.to_maxi.coverage' $SAMPLE'.to_maxi.sorted.bam'
mosdepth -n -Q 20 -i 2 $SAMPLE'.to_ref.coverage' $SAMPLE'.to_ref.sorted.bam'

#Then extract calculations
MAXI_FILE=$1'.to_maxi.coverage.mosdepth.summary.txt'
MINI_FILE=$1'.to_ref.coverage.mosdepth.summary.txt'
OUT_FILE=$1'.mO_copynumber'

maxi=$(grep 'MK584625.1' $MAXI_FILE | awk '{$4 = $4 / 30; print $4}')
grep 'mO' $MINI_FILE | awk '{$4 = $4 / '$maxi'; print $1, $4}' > $OUT_FILE


