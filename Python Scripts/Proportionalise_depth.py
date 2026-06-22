#!/usr/bin/python3

import sys
#print('open')
depth_file = sys.argv[1]

lowest_depth = 10000000000
mini_dict = {}

with open(depth_file, 'r') as f: 
	for line in f:
		x = line.split()
		#print('{} {}'.format(x[1], x[0]))
		if 'chrom' in line or 'total' in line: 
			continue #skip these lines 
		else: 
			mini_id = x[0] 
			mini_depth = x[1]
			mini_dict[mini_id] = mini_depth
			#print('{} id with depth {}'.format(mini_id, mini_depth))
			if float(mini_depth) < float(lowest_depth): 
				lowest_depth = float(mini_depth) 
print('{} is the lowest depth'.format(lowest_depth))

print('id raw prop')
for item in mini_dict.keys(): 
	orig_depth = float(mini_dict[item]) 
	prop_depth = int(orig_depth/lowest_depth)
	print('{} {} {}'.format(item, orig_depth, prop_depth))

