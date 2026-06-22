#! /usr/bin/python

import sys
import Bio
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation 
from pprint import pprint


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
                #print feature.extract(s.seq) 
		#pprint(vars(feature))
		first_start = feature.location.start
		first_end = feature.location.end 
		if int(first_start) <= 100:
			new_start = 0
		else:
			new_start = int(first_start) - 100
		if int(first_end) >= 27880:
			new_end = 27980
		else:
			new_end = int(first_end) + 100
		feature.location = FeatureLocation(new_start, new_end) 
		#pprint(vars(feature))
		print feature.extract(s.seq)

