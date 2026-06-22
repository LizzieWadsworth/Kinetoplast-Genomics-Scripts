#!/usr/bin/python 

#simple program to convert fastq file to fasta file with >SEQ_ID as header
# takes the 1st argument as an input file, prints result so you can check format before outputting result into another file

import sys 

inputfile = sys.argv[1]
count = 1
with open(inputfile) as fq: 
	for line in fq:
		f = line.split()
		if '@M' in line: #matches the header line
			seqID = f[0]			
			header = '>SEQ_', str(count) # changes header to >SEQ_ID where ID is a number denoted by count
			head = ''.join(header)
			count += 1
			for i in range(1): #prints the next line 
				sequence = next(fq)
				print head, '\n', sequence, 
						# last comma prevents blank lines between entries 

