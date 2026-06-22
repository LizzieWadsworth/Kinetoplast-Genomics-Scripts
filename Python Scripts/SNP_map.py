#!/usr/bin/python3

import sys
import re 
from collections import defaultdict
import matplotlib.pyplot as plt
import numpy as np
from operator import itemgetter


SNP_file_list = sys.argv[1]
SNP_files = []
mOs = []
SNPdict = defaultdict(list)
Timepoints = []

with open(SNP_file_list) as f:
	for line in f:
		SNP_files.append(line.strip())
f.close()

replicate = ''

for item in SNP_files:
	#print(item)
	regex = '.*T([0-9]*)(.?).SNPs.frq'
	matches = re.findall(regex, item)
	time = int(matches[0][0])
	if time not in Timepoints:
		Timepoints.append(time)
	if time == '0':
		continue
	else:
		replicate = matches[0][1]
		#print(replicate)
	with open(item, 'r') as f:
		for line in f: 
			x = line.split()
			mO = x[0]
			if mO not in mOs:
				mOs.append(mO)
			SNP = x[1]
			Prop = int(float(x[5])*100)
			#print('{} has SNP {} at proportion {}\n'.format(mO, SNP, Prop))
			SNPkey = mO + '_' + SNP
			#print('{}\n'.format(SNPkey))
			SNPdict[SNPkey].append([time, Prop])
	f.close()

for mini in mOs:
	fig = plt.figure()
	ax = plt.axes()
	plt.style.use('Solarize_Light2')
	ax.set_facecolor('white')
	plt.ylabel('% occurance of SNP')
	plt.xlabel('Week sampled')
	plt.ylim(0,100)
	for item in SNPdict.keys():
		if mini in item: 
			#print('{} {}\n'.format(item, SNPdict[item]))
			#coords = np.array(SNPdict[item])
			#print(coords)
			x1, y1 = zip(*SNPdict[item])
			for time in Timepoints:
				if time not in x1:
					SNPdict[item].append([time, 0]) # adds 0 to any timepoint missing SNP		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			rm = mini + '_'
			plt.plot(x, y, label = item.replace(rm,''))
	plt.xticks(x)	
	ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
	title = 'SNPs for ' + mini + ', Replicate ' + replicate 
	plt.title(title)
	figname = mini + '.SNPs.png'
	plt.savefig(figname, bbox_inches='tight')
	plt.close() #closes figure for that title


#for item in mOs:
#	print(item)




