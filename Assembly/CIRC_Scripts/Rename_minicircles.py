#!/usr/bin/python3

import sys

filename = sys.argv[1]
data = ''
with open(filename, 'r') as f:
	count = 1	
	data = f.readlines()
#print(data)

with open(filename, 'w') as f:
	f.seek(0)
	for line in data:
	#print(line)
		if '>' in line:
			f.write(">{}_{:0=3d}\n".format(filename.strip(".fa"), count))
			count += 1
		else:
			f.write("{}\n".format(line.strip()))
	f.truncate()



