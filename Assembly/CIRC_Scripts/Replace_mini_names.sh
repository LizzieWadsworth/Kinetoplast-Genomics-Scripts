#!/bin/sh

inputfile=$1
minifile=$2

while IFS=' ' read line; do
	set -- $line
	#echo $2 $1
	sed -i s/$2/$1/g $minifile  
	
done < $1





