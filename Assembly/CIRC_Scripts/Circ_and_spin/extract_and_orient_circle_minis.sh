#! /bin/sh

FILES=$1/*.chp.cap.ace

for f in $FILES
do 

	Extract_circularised_minis.py $f >> $2
	echo "#####done processing $f          ############################"
done


