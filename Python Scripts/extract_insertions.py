#!/usr/bin/python3

import sys
from Bio import SeqIO

ed_file = sys.argv[1]
ed_seqs = {}

records2 = SeqIO.parse(ed_file, "fasta")

for seq_record2 in records2:
	ed_seqs[seq_record2.id] = str(seq_record2.seq)


#print("moving")
for item in ed_seqs.keys():
	#if "v" not in item and "COX2" not in item and "ND9" not in item:
		#print(item)
	item_head = item
	edited_seq = ed_seqs[item]
	#print(item_head, item_uned_head)
	x = 0
	while x < len(edited_seq):
		if edited_seq[x] == 't':
				print(item_head, x, x+1) 
				x+=1
		else:
				x+=1
