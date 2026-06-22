#! /usr/bin/python

import sys
import Bio
from Bio import SeqIO, Seq
from pprint import pprint
from Bio.Alphabet import generic_dna, generic_protein

gen_file = sys.argv[1]
rep_file = sys.argv[2]
out_file = sys.argv[3]
#print embl_file

#for record in SeqIO.parse(embl_file, "embl"):
#	print record

s = SeqIO.read(gen_file, "genbank")
r = SeqIO.read(rep_file, "fasta", generic_dna)
#print ">" + s.id + "_complete_maxicircle_sequence" 
s.seq = r.seq

out_name = str(out_file) + "_maxicircle.genbank"
SeqIO.write(s, out_name, "genbank")

#for feature in s.features:
#	if feature.type == 'gene':
#		#print feature.type	
#		#pprint(vars(feature))
#		head = feature.qualifiers['gene']
#		print '>' + head[0] 
#		print feature.extract(s.seq)

