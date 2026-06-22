#!/bin/sh

while read sample; do 
	cd $sample
	freebayes -f ~/Database_files/Tbb_EATRO1125_maxicircle.fa -iXu -v $sample'.to_maxi.SNPs.vcf' $sample'.to_maxi.sorted.bam'
	~/Documents/python_scripts/Freebayes_to_SNP_with_freq.py $sample'.to_maxi.SNPs.vcf' > $sample'.Maxi_SNPs.frq'
	cd .. 
done < $1
