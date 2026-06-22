#!/usr/bin/python3

import sys
from Bio import SeqIO

uned_file = sys.argv[1]
ed_file = sys.argv[2]

uned_seqs = {}
ed_seqs = {}

records = SeqIO.parse(uned_file, "fasta")
records2 = SeqIO.parse(ed_file, "fasta")

for seq_record in records: 
	uned_seqs[seq_record.id] = str(seq_record.seq)

for seq_record2 in records2:
	ed_seqs[seq_record2.id] = str(seq_record2.seq)


#print("moving")
for item in ed_seqs.keys():
	#if "v" not in item and "COX2" not in item and "ND9" not in item:
		#print(item)
	item_head = item
	edited_seq = ed_seqs[item]
	#item_uned_head = item_head.replace("Tb","").replace("ed", "").replace("_v1", "").replace("_v2", "").upper().replace("CO","COX")
	# if using Nick unedited & edited mRNA files, have same header
	item_uned_head = item_head.replace('_ed','').replace('_v1','').replace('_v2','')
	#print(item_head, item_uned_head)
	unedited_seq = uned_seqs[item_uned_head]
	x = 0
	y = 0 
	count = 0
	if len(unedited_seq) < len(edited_seq):
		while x < len(unedited_seq):
			if unedited_seq[x].upper() == edited_seq[y].upper():
				x+=1
				y+=1
			elif edited_seq[y].upper() == 'T':
				y +=1
			elif unedited_seq[x].upper() == 'T':
				count +=1
				print(item_head, y, y+1)
				x+=1
			else:
				print("Error at uned", unedited_seq[x], "and ed", edited_seq[y])
				x+=1
				y+=1
	elif len(edited_seq) <= len(unedited_seq):
		while y < len(edited_seq):
			if unedited_seq[x] == edited_seq[y]:
				x+=1
				y+=1
			elif edited_seq[y].upper() == 'T':
				y +=1
			elif unedited_seq[x].upper() == 'T':
				count +=1
				print(item_head, y, y+1)
				x+=1
			else:
				print("Error at uned", unedited_seq[x], "and ed", edited_seq[x])
				x+=1
				y+=1
		
#print(uned_seqs) 
#print(ed_seqs)
#x = 0 
#y = 0
#count = 0
#while x < len(rps12uned): 
#	if rps12uned[x] == rps12ed[y]:
#		x+=1
#		y+=1
#	elif rps12ed[y].upper() == 'U':
#		y+=1
#	elif rps12uned[x].upper() == 'U': 
#		count +=1
#		print(count, " del @ ", x, x + 1)
#		x+=1 
#	#print(x, y)
		
