#! /usr/bin/python 

import sys 
import re 

contigfile = sys.argv[1]
file = open(contigfile, 'r')

Longest = 0

for line in file:
	if 'Query' in line: 
		f = line.split() 
		head = f[1]
	if 'Length' in line:
		match=re.search('Length=(.*)', line)
		new_len = float(match.group(1))
		if new_len > Longest:  
			Longest = new_len
	elif 'Identities' in line:
		match=re.search(' Identities = (.*)/(.*) \(.* ', line)
		#print line, " 1: ", match.group(1), " 2: ", match.group(2) #, " 3: ", match.group(3)
		id_length = float(match.group(2))
		if id_length == Longest: 
			print "100 % match ", head 
		elif id_length > Longest: 
			print "You've made an error here ", id_length, " ",  Longest, " ", head 
		else: 
			#calculate the percentage found in the match
			percent = (id_length / Longest) * 100 
			print percent, " % match ", id_length, " ", Longest, " ", head
		Longest = 0 # resets Longest for next minicircle comparison 
