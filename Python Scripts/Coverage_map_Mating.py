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
	covfile = item + '.mO_copynumber'
	with open(covfile, 'r') as f:
		for line in f: 
			x = line.split()
			mO = x[0]
			if mO not in mOs:
				mOs.append(mO)
			Cov = float(x[1])
			#print('{}\n'.format(SNPkey))
			SNPdict[mO].append([item, Cov])
	f.close()

cs = ['olive', 'yellowgreen', 'greenyellow', 'forestgreen', 'darkgreen', 'darkcyan']

for mini in mOs:
	fig = plt.figure()
	ax = plt.axes()
	plt.style.use('Solarize_Light2')
	ax.set_facecolor('white')
	plt.ylabel('Number minicircles/network')
	plt.xlabel('Week sampled')
	#plt.ylim(0,100)
	x, y = zip(*SNPdict[mini])	
	plt.bar(x, y, color=cs)
	plt.xticks(x)	
	#ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
	title = 'Coverage for ' + mini 
	plt.title(title)
	figname = mini + '.Cov.png'
	plt.savefig(figname, bbox_inches='tight')
	plt.close() #closes figure for that title


#fig = plt.figure()
#ax = plt.axes()
#plt.style.use('Solarize_Light2')
#ax.set_facecolor('white')
#plt.ylabel('Number minicircles/network')
#plt.xlabel('Week sampled')
#for mini in mOs:
#	coords = sorted(SNPdict[mini], key=itemgetter(0)) # sort based on x value
#	x, y = zip(*coords)
#	plt.plot(x, y, label = mini)
#plt.xticks(x)
#ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
#title = 'Coverage for ' + mini + ', Replicate ' + replicate 
#plt.title(title)
#figname = 'All_minis.Cov.png'
#plt.savefig(figname, bbox_inches='tight')
#plt.close() #closes figure for that title


