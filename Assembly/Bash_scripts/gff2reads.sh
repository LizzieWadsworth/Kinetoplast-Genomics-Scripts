#! /bin/sh 

sed 's/=/ /g' | sed 's/;/ /g' |sed 's/>/ /g' | awk '{print $1,$10,$19}' | sed 's/U/T/g' |awk '{print ">"$1"_"$2"\n"$3}' 
