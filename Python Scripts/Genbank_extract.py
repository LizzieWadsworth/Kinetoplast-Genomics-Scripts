#! /usr/bin/python

import sys
import Bio
from Bio import SeqIO
from pprint import pprint

gen_file = sys.argv[1]
#print embl_file

#for record in SeqIO.parse(embl_file, "embl"):
#	print record

s = SeqIO.read(gen_file, "genbank")

#print ">" + s.id + "_complete_maxicircle_sequence" 
#print s.seq

for feature in s.features:
	if feature.type == 'gene':
#		#print feature.type	
		#pprint(vars(feature))
		head = feature.qualifiers['gene']
		print '>' + head[0] 
		print feature.extract(s.seq)

