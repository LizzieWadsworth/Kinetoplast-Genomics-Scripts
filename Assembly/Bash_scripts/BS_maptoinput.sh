#!/bin/sh

sample=$1 

cd $sample 

mkdir Remap && cd Remap 

cp ../$sample'.minicircles.fa' . 

Map_input_to_assembly.sh $sample'.minicircles.fa' ../$sample $sample
