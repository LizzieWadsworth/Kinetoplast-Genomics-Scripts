#! /bin/sh

FILES=$1/*

for f in $FILES
do 

	cap3  "$f" -o 16
	echo "#####done processing $f          ############################"
done


