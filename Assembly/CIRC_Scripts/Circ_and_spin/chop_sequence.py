#! /usr/bin/python 

import sys 
import re 

headers = []
currentseq = ''

for line in sys.stdin:
	if '>' in line:currentseq = line[:-1]
	
	else:
		currentseq2 = currentseq.replace(">","").replace("  ","")+".chp"
		with open(currentseq2,'w') as fileout:		
			fileout.write(currentseq+'_1st_half'+'\n'+line[:(len(line)/2)]+'\n'+currentseq+'_2nd_half'+'\n'+line[-len(line)/2:-1])
