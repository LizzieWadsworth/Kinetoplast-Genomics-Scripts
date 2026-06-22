#!/usr/bin/python3

# Uses pyvenn https://pypi.org/project/venn/

import sys
import matplotlib.pyplot as plt
from venn import venn

mini_sets = {}
for item in sys.argv:
	if '.hdr' in item:
		file1 = item
		with open(file1, 'r') as f:
			head = file1.replace('.hdr','')
			#minis = []
			for line in f:
				#minis.append(line.strip())
				try:
					mini_sets[head].add(line.strip())
				except KeyError:
					mini_sets[head] = {line.strip()}
			#mini_sets[head] = minis


venn(mini_sets)
plt.savefig('demo.png', bbox_inches='tight')

