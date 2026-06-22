#!/bin/sh

while read sample; do 	
	BS_maptoinput.sh $sample &
done < $1
