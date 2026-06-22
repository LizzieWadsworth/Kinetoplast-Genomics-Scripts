#! /usr/bin/python

import sys

heads = []
seqs = []

count = 0
for line in sys.stdin: 
	f = line.split()
	if '>' in line and count < 1:
		head = f[0] 
		sequence = ''
		heads.append(head) 
		count += 1
		continue 	
	if '>' in line and count >= 1:			
		head = f[0]
		if sequence != '':		
			seqs.append(sequence)			
			sequence = ''
		heads.append(head)
		count += 1
	else: 
		f = line.split()		
		sequence += f[0]
seqs.append(sequence) 

#print heads, seqs

i = 0
while i < count: 
	print heads[i]
	print seqs[i]
	i += 1
