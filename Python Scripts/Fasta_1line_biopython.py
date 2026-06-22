#!/usr/bin/python3

#uses Biopython to convert sequences to 1 line fasta formats

import sys
from Bio import SeqIO

seq_file = sys.argv[1]

records = SeqIO.parse(seq_file, "fasta")

for seq_record in records: 
	head = '>'+seq_record.id
	print(head)
	sequence = str(seq_record.seq)
	print(sequence)


