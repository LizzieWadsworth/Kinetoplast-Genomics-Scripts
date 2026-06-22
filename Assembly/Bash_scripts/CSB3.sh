#! /bin/sh

FILES=$1/*

for f in $FILES
do 
	
	CSB3=$(cat $f | egrep 'GGGGTTGGTGT|ACACCAACCCC|GGGGTTAGTGT|ACACTAACCCC' -c)
	total_reads=$(cat $f | wc -l | awk '{print $1/4}')
	echo "$f\t$CSB3\t$total_reads"
		
done
