#!/bin/bash

#Make sure only 1 _{1/2}.fq.gz file in folder 
#using cp not mv due to paranoia. Can use mv if space is an issue

folderlist=$1

while read foldername; do
	fq1=$foldername/*1.fq.gz
	fq2=$foldername/*2.fq.gz
	cat $fq1 > $foldername/$foldername'_1.fq.gz'
	cat $fq2 > $foldername/$foldername'_2.fq.gz'
done < $folderlist




