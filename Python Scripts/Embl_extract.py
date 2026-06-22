#! /usr/bin/python

import sys
import Bio
from Bio import SeqIO

embl_file = sys.argv[1]
#print embl_file

#for record in SeqIO.parse(embl_file, "embl"):
#	print record

s = SeqIO.read(embl_file, "embl")

#print ">" + s.id + "_complete_maxicircle_sequence" 
#print s.seq

for feature in s.features:
	if feature.type == 'gene':
#		#print feature.type	
		print '>' + feature.qualifiers.get('label')[0] 
		print feature.extract(s.seq)

