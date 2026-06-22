#! /usr/bin/python

######################################################
##                                                  ##
##        Only works roughly on output gff files!   ##
##                                                  ##
######################################################



import sys 
#import regex
import re	
sys.stdout.flush()


def complement(seq): 
	complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'} 
	complseq = [complement[base] for base in seq] 
	return complseq

def reverse_complement(seq): 
	seq = list(seq) 
	seq.reverse() 
	return ''.join(complement(seq))

#pipe in the alignment and split the required lines into lists 
for line in sys.stdin:
	f = line.split()
	if '>' in line: 
		print f[0]
	else:
		f = line.split()
		revcomp = reverse_complement(f[0])
		print revcomp
		
	
