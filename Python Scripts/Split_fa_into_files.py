#! /usr/bin/python3

import sys
import Bio
from Bio import SeqIO

fa_file = sys.argv[1]

for item in SeqIO.parse(fa_file, 'fasta'):
	newfile = item.id + '.fa'	
	#print(newfile)
	with open(newfile, 'w') as f:
		f.write('>{}\n{}\n'.format(item.id, item.seq))

f.close
	#print(item.seq)

