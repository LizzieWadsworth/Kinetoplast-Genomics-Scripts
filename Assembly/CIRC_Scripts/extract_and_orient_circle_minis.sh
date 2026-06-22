#! /bin/sh

FILES=$1/*.chp.cap.ace

for f in $FILES
do 

	python3 ~/Documents/Kingston/Research/Bioinformatic_Scripts/FromPhD/Scripts/Assembly/CIRC_Scripts/Extract_and_orient_circular_minis_from_CAP3_output.py $f >> $2
	echo "#####done processing $f          ############################"
done


