#!/usr/bin/python3

import sys
import re 
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
from operator import itemgetter

def linsty(rep): 
	complement = {'A': '-', 'B': '--', 'C': ':'} 
	return complement[rep]

SNP_file_list = sys.argv[1]
SNP_files = []
mOs = []
SNPdict = defaultdict(list)
Timepoints = []

with open(SNP_file_list) as f:
	for line in f:
		SNP_files.append(line.strip())
f.close()

replicate = 'X'

reptimes = defaultdict(list)
reptimes['A'].append(0)
reptimes['B'].append(0)
reptimes['C'].append(0)

for item in SNP_files:
	#print(item)
	regex = '.*T([0-9]*)(.?).mO_copynumber'
	matches = re.findall(regex, item)
	time = int(matches[0][0])
	if time not in Timepoints:
		Timepoints.append(time)
	if time != 0:
		replicate = matches[0][1]
		reptimes[replicate].append(time)
		#print(replicate)
	with open(item, 'r') as f:
		for line in f: 
			x = line.split()
			mO = x[0]
			if mO not in mOs:
				mOs.append(mO)
			Cov = float(x[1])
			#print('{} has SNP {} at proportion {}\n'.format(mO, SNP, Prop))
			if time == 0:	
				# separate SNP entry for all 3 replicates for T0		
				SNPkey = mO + '_A'
				SNPdict[SNPkey].append([time, Cov])

				SNPkey = mO + '_B'
				SNPdict[SNPkey].append([time, Cov])

				SNPkey = mO + '_C'
				SNPdict[SNPkey].append([time, Cov])
			#print('{}\n'.format(SNPkey))
			else: 			
				SNPkey = mO + '_' + replicate
				SNPdict[SNPkey].append([time, Cov])
	f.close()


for mini in mOs:
	names = []	
	fig = plt.figure()
	ax = plt.axes()
	plt.style.use('Solarize_Light2')
	ax.set_facecolor('white')
	plt.ylabel('Number minicircles/network')
	plt.xlabel('Week sampled')
	#plt.ylim(0,100)
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			#rm = mini + '_'
			#lab = item.replace(rm,'')[:-2]
			plt.plot(x, y, linestyle=linsty(rep), label = rep)
	plt.xticks(x)
	ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
	title = 'Coverage for ' + mini + ', All replicates' 
	plt.title(title)
	figname = mini + '.Cov.png'
	plt.savefig(figname, bbox_inches='tight')
	plt.close() #closes figure for that title







