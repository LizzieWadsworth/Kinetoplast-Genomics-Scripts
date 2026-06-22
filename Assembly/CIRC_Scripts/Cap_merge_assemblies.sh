#! /bin/sh


mkdir Merge_assemblies && cd Merge_assemblies
cat ../*CIRC/*circ* > All_assembled_circ_minis.fa
cap3 All_assembled_circ_minis.fa > cap_output.log




