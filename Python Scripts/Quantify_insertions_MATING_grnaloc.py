#!/usr/bin/python

import string 
import sys 
import math 
import matplotlib.pyplot as plt 
import re 
import numpy as np 
from collections import defaultdict

'''this is a script to quatify the diting capacity of a dataset'''
#input  = data.gff, editing_events.bed 
#output = editing events that are not covered by a gRNA 
#possibly produce a plot of this

import sys
insert_file = sys.argv[1]
gRNA_file = sys.argv[2]

f= open(insert_file, 'r')



def find_between( s, first, last ):
	try:
		start = s.index( first ) + len( first )
		end = s.index( last, start )
		return s[start:end]
	except ValueError:
		return ""

bed_dict = dict()

for bed in f:
	insertion_event = bed.split()
	#if insertion_event[0]!='Tba6ed':continue
	if insertion_event[0]  in bed_dict:
               	bed_dict[insertion_event[0]].append(int(insertion_event[1]))
       	else:
               	bed_dict[insertion_event[0]] = [int(insertion_event[1])]



covered_list = [] 
covered_bed = dict()
not_covered=[]
f.close() 
with open(gRNA_file, 'r') as f:
	for line in f:
		grna = line.split()
		# input should be in format >BSF_H196_001 II  ND7 308 346
	        #print find_between(grna[8],'=',';'), grna[0], grna[3], grna[4]
	        #print bed_dict[grna[0]]
		try: bed_dict[grna[2]]
		except KeyError:
			tmp = str(grna[2]) + '_v1' 
			v2 = str(grna[2]) + '_v2'
			grna[2] = tmp
			for insertion in bed_dict[v2]:
                     	   if int(grna[3]) < int(insertion) < int(grna[4]):
                        	#       print grna[0]+' '+str(insertion)+' is covered by '+find_between(grna[8],'=',';')
                                	if v2 in covered_bed:
                                        	covered_bed[v2].append(insertion)
                                	else:
                                        	covered_bed[v2] = [insertion]
		for insertion in bed_dict[grna[2]]:
			if int(grna[3]) < int(insertion) < int(grna[4]):
			#	print grna[0]+' '+str(insertion)+' is covered by '+find_between(grna[8],'=',';')		
				if grna[2] in covered_bed:
					covered_bed[grna[2]].append(insertion)
				else:
					covered_bed[grna[2]] = [insertion]


f.close()

gff = []

covered_dict={}



for key, value in covered_bed.iteritems():
	uniqvalue  = set(value)
	uq_list=list(uniqvalue)
	print "depth zero=",key,[x for x in bed_dict[key] if x not in uq_list] # [x for x in l1 if x not in l2]
	covered_dict[key]=uniqvalue
	gff.append(len(uniqvalue))  
gff_total  = sum(gff)	
print "Insertions/deletions covered "+str(gff_total)

#print covered_dict

total_editing = []
for key, value in bed_dict.iteritems():
	if key in covered_dict:
		print key,len(value),str(len(covered_dict[key]))+"/"+str(float(len(covered_dict[key]))/float(len(value)*100))
	total_editing.append(len(value))
print "total number of editing events "+str(sum(total_editing))
print "not covered "+str(sum(total_editing)-(gff_total))	
print str((float(gff_total)/float(sum(total_editing))*100)) +'% of editing events are covered by this data set'







