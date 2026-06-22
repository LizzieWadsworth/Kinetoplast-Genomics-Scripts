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
	regex = '.*T([0-9]*)(.?).mO_copynumber'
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
			Cov = float(x[1])
			#print('{}\n'.format(SNPkey))
			SNPdict[mO].append([time, Cov])
	f.close()

for mini in mOs:
	fig = plt.figure()
	ax = plt.axes()
	plt.style.use('Solarize_Light2')
	ax.set_facecolor('white')
	plt.ylabel('Number minicircles/network')
	plt.xlabel('Week sampled')
	#plt.ylim(0,100)
	x1, y1 = zip(*SNPdict[mini])	
	coords = sorted(SNPdict[mini], key=itemgetter(0)) # sort based on x value
	x, y = zip(*coords)
	rm = mini + '_'
	plt.plot(x, y, label = mini)
	plt.xticks(x)	
	ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
	title = 'Coverage for ' + mini + ', Replicate ' + replicate 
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


