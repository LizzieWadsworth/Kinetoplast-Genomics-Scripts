import sys 
import re 

headers = []
currentseq = ''

for line in sys.stdin:
	if '>' in line:
		currentseq = line[:-1]
	else:
		linelen = round(len(line)/2)
		currentseq2 = currentseq.replace(">","").replace(" ","")+".chp"
		with open(currentseq2,'w') as fileout:		
			fileout.write(currentseq+'_1st_half'+'\n'+line[:linelen]+'\n'+currentseq+'_2nd_half'+'\n'+line[-linelen:-1])
