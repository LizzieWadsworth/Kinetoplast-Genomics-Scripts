#!/bin/sh

while read sample; do
	Calculate_coverage.sh $sample &
done < $1
