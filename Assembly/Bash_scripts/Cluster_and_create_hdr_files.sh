#!/bin/sh

#Folder=$1

#cd $Folder

#ls *.fa > Samples.txt

#cat *.fa > ALL_UNCOLLAPSED.fa
#vsearch --cluster_fast ALL_UNCOLLAPSED.fa --id 0.95 --qmask none --centroids ALL_COLLAPSED.fa > cluster.log 2>&1

while read item; do
	Sample=$(basename $item ".fa")
	#echo $Sample
	vsearch --usearch_global $item --db ALL_COLLAPSED.fa --id 0.95 --qmask none --dbmask none --dbmatched $Sample'.dbmatched.fa' > $Sample'.vsearch.log' 2>&1
	grep '>' $Sample'.dbmatched.fa' | sed 's/>//g' > $Sample'.dbmatched.hdr' 
done < Samples.txt

mkdir Fa_files Hdr_files Log_files 
mv *.fa Fa_files 
mv *.log Log_files 
mv *.hdr Hdr_files
