#!/usr/bin/python



############################################################
# This script uses a simple dictionary to count the occurance of every sequence
# Each sequence is used as a key for the dictonary 
# Original headers are discarded 
# Counts of number of occurances of each sequence are stored in the new head
###################################################################

import sys 
import re
#def str.count(sub[, start[, end]])


header_list = []
seq_list = {}

with open(sys.argv[1], 'r') if len(sys.argv) > 1 else sys.stdin as fq:
	for line in fq:
		if '>' in line:
			continue
		else:
			seq = line.strip()	# remove the trailing \n
			#use sequence as key in dictionary 
			#use dict info to record number of occurances of each sequence		
			if seq in seq_list.keys(): 
				seq_list[seq] += 1 
			else:
				seq_list[seq] = 1 

count = 1
for item in seq_list.keys():
	#Give each sequence a number and combine with the count for number of occurances of that 	 sequence
	header_info = ">SEQ_", str(count), "_", str(seq_list[item]) 
	head = "".join(header_info)
	print head
	print item
	count +=1

