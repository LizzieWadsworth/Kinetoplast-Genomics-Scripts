#! /bin/sh

# alteration of CSB3.sh to remove the allowance of the GGGGTTGATGT variation of the motif 

FILES=$1/*

for f in $FILES
do 
	
	#CSB3=$(cat $f | egrep 'GGGGTTGGTGT|ACACCAACCCC|GGGGTTAGTGTA|TACACTAACCCC' -c)
	CSB3=$(cat $f | egrep 'GGGGTTGGTGTA|TACACCAACCCC' -c)
	total_reads=$(cat $f | wc -l | awk '{print $1/4}')
	echo "$f\t$CSB3\t$total_reads"
		
done
