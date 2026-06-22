#!/usr/bin/python3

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
			if len(new_nt) > 1: 
				continue
			else: 
				pattern = '(.*):(.*):(.*):(.*):(.*):(.*):(.*)'
				#print(x[9])
				m = re.match(pattern, x[9])
				#print(m.group(1))
				gt = m.group(1)
				dp = float(m.group(2))
				r0 = m.group(3)
				qr = m.group(4)
				a0 = float(m.group(5))
				qa = m.group(6)
				gl = m.group(7)
				#print(str(dp) + " " + str(a0))
				if dp >= 50:
					ps = (a0 / dp) * 100
					if ps >= 90:
						print('{} {} {}'.format(chrom, pos, get_val(new_nt)))
					#print(ps)				
				#sys.exit()
				




