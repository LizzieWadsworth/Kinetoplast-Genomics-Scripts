#! /bin/sh

Minis=$1

cat tmp.$Minis.csb3contigs.fasta | fasta1line.ss > $Minis.1line.minis.fa

mkdir $Minis'_CIRC'
cd $Minis'_CIRC'
mkdir 'chop' && cd 'chop'
cat ../../$Minis.1line.minis.fa | chop_sequence.py 
cd ..
cap_batch.sh chop > cap.log
extract_and_orient_circle_minis.sh chop $Minis'.circ.minis.fa' > extract.log 2> Minicircles_missing_CSB1.fa
cp $Minis'.circ.minis.fa' ../


