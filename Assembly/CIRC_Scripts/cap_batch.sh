#! /bin/sh

FILES=$1/*

for f in $FILES
do 

	/Users/lizzie/Documents/Kingston/Research/Bioinformatic_Scripts/FromPhD/Scripts/Assembly/CIRC_Scripts/cap3  "$f" -o 16
	echo "#####done processing $f          ############################"
done


