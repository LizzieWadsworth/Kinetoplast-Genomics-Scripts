#!/usr/bin/python3

import sys
import re

snpfile = sys.argv[1]

with open(snpfile, 'r') as f:
	for line in f:
		l = line.split()
		#print(l[2])
		try:
			a = int(re.match('A/([0-9]*),', l[2]).group(1))
		except AttributeError:
			a = 0
		try:
			t = int(re.match('.*T/([0-9]*),', l[2]).group(1))
		except AttributeError:
			t = 0
		try:
			g = int(re.match('.*G/([0-9]*),', l[2]).group(1))
		except AttributeError:
			g = 0
		try:
			c = int(re.match('.*C/([0-9]*),', l[2]).group(1))
		except AttributeError:
			c = 0
		#print('{} {} {} {}'.format(a, c, g, t))
		atgc = int(a) + int(c) + int(g) + int(t)
		biggest_nt = max(a, c, g, t)
		#print(biggest_nt)
		pc_biggest = float(biggest_nt) / float(atgc)
		#print(pc_biggest)
		if pc_biggest <= 0.70: 
			print(line.strip())



