#!/usr/bin/python 

#simple program to convert fastq file to fasta file with >SEQ_ID as header
# takes the 1st argument as an input file, prints result so you can check format before outputting result into another file

import sys 

inputfile = sys.argv[1]

with open(inputfile) as fq: 
	for line in fq:
		f = line.split()
		if '>' in line: #matches the header line
			seqID = f[0]
		count = 1
		start_pos = 0
		end_snapshot = 120			
		for i in range(1): #gets the next line 
			orig_seq = next(fq) 
			#print orig_seq, len(orig_seq)
			while len(orig_seq) > end_snapshot:
				new_header = seqID, '_', str(count)
				head = ''.join(new_header) 
				new_seq = orig_seq[start_pos:end_snapshot]
				print head
				print new_seq #, len(new_seq)
				start_pos += 60
				end_snapshot = start_pos + 120
				count += 1
			start_pos = end_snapshot - 120
			new_header = seqID, '_', str(count)
			head = ''.join(new_header) 
			print head
			print orig_seq[start_pos:], #len(orig_seq[start_pos:])





			'''header = '>SEQ_', str(count) # changes header to >SEQ_ID where ID is a number denoted by count
			head = ''.join(header)
			count += 1
			for i in range(1): #prints the next line 
				sequence = next(fq)
				print head, '\n', sequence, 
						# last comma prevents blank lines between entries '''

