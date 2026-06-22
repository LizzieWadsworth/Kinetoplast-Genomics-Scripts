#!/usr/bin/python3

# INPUT -- vcf from Freebayes
# ONLY LOOKS AT SNPs
# OUTPUT 
# CHROM POS NEW_NT FREQ
# Numerical value used for NEW_NT for ease { C = 1, T = 2, G = 3, A = 4}
# Freq output as a value between 0 and 1



import sys
import re

def get_val(nt):
	if nt == "C":
		return 1
	elif nt == "T":
		return 2
	elif nt == "G": 
		return 3
	elif nt == "A": 
		return 4


snpfile = sys.argv[1]

with open(snpfile, "r") as f: 
	for line in f: 
		if "#" in line:
			continue
		else:
			x = line.split()
			chrom = x[0] 
			pos = x[1]
			new_nt = x[4]
			if len(new_nt) > 1: # ignore complex mutations
				continue
			else: 
				pattern = '(.*):(.*):(.*):(.*):(.*):(.*):(.*):(.*)'
				#print(x[9])
				m = re.match(pattern, x[9])
				#print(m.group(1))
				gt = m.group(1)
				dp = float(m.group(2))
				ad = m.group(3) # DEPENDS ON FREEBAYES VERSION !! 
				r0 = m.group(4)
				qr = m.group(5)
				a0 = float(m.group(6))
				qa = m.group(7)
				gl = m.group(8)
				#print(str(dp) + " " + str(a0))
				if dp >= 5:
					ps = (a0 / dp) * 100
					if ps >= 5:
						print('{} {} {} {}'.format(chrom, pos, get_val(new_nt), (a0 / dp)))
					#print(ps)				
				#sys.exit()
				




