#!/usr/bin/python3

import sys
import re 
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
from operator import itemgetter
from statistics import mean

def linsty(rep): 
	complement = {'A': '-', 'B': '--', 'C': ':'} 
	return complement[rep]

SNP_file_list = sys.argv[1]
SNP_files = []
mOs = []
SNPdict = defaultdict(list)
Timepoints = []
A_cov = defaultdict()
B_cov = defaultdict()
C_cov = defaultdict()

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
				if time in A_cov.keys():
					A_cov[time] += Cov
				else:
					A_cov[time] = Cov

				SNPkey = mO + '_B'
				SNPdict[SNPkey].append([time, Cov])
				if time in B_cov.keys():
					B_cov[time] += Cov
				else:
					B_cov[time] = Cov

				SNPkey = mO + '_C'
				SNPdict[SNPkey].append([time, Cov])
				if time in C_cov.keys():
					C_cov[time] += Cov
				else:
					C_cov[time] = Cov
				#print('{}\n'.format(SNPkey))
			else: 			
				SNPkey = mO + '_' + replicate
				SNPdict[SNPkey].append([time, Cov])
				if replicate == 'A':
					if time in A_cov.keys():
						A_cov[time] += Cov
					else:
						A_cov[time] = Cov
				elif replicate == 'B':
					if time in B_cov.keys():
						B_cov[time] += Cov
					else:
						B_cov[time] = Cov
				elif replicate == 'C':
					if time in C_cov.keys():
						C_cov[time] += Cov
					else:
						C_cov[time] = Cov
	f.close()
plt.style.use('Solarize_Light2')
fig = plt.figure()
ax = plt.axes()
#plt.style.use('seaborn')
ax.set_facecolor('white')
plt.ylabel('Total minicircle number/30 Maxicircles')
plt.xlabel('Week Sampled')
Av = []
A_vals = []
for item in A_cov:
	#item = x (0, 2, 4) 
	#A_cov[x] = y 
	x1 = item
	y1 = A_cov[x1]
	A_vals.append([x1, y1])
	Av.append([x1, y1])

coords = sorted(A_vals, key=itemgetter(0)) # sort based on x value
x, y = zip(*coords)
plt.plot(x, y, label = 'A')
B_vals = []
for item in B_cov:
	#item = x (0, 2, 4) 
	#A_cov[x] = y 
	x1 = item
	y1 = B_cov[x1]
	B_vals.append([x1, y1])
	Av.append([x1, y1])

coords = sorted(B_vals, key=itemgetter(0)) # sort based on x value
x, y = zip(*coords)
plt.plot(x, y, label = 'B')
C_vals = []
for item in C_cov:
	#item = x (0, 2, 4) 
	#A_cov[x] = y 
	x1 = item
	y1 = C_cov[x1]
	C_vals.append([x1, y1])
	Av.append([x1, y1])

coords = sorted(C_vals, key=itemgetter(0)) # sort based on x value
x, y = zip(*coords)
plt.plot(x, y, label = 'C')
title = 'Total mO number over time, relative to Maxi' 
plt.title(title)
figname = 'Total_mO_number.png'
ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
plt.xticks(x)
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title 

Tav = []
for time in Timepoints:
	total = [] 
	for item in Av:
		if item[0] == time:
			total.append(item[1])
	m = mean(total)
	mmi = min(total)
	mm = m - mmi
	mbi = max(total)
	mb = mbi - m
	Tav.append([time, m, mm, mb])
coords = sorted(Tav, key=itemgetter(0)) # sort based on x value
x, y, ym, yb = zip(*coords)


fig = plt.figure()
ax = plt.axes()
ax.set_facecolor('white')
plt.ylabel('Total minicircle number/30 Maxicircles')
plt.xlabel('Week Sampled')
error = [ym, yb] 
ax.errorbar(x, y, yerr=error, c='green', fmt = 'o', ecolor='lightgrey', elinewidth = 2, capsize=0)

figname = 'Av_Total_mO_number.png'
plt.xticks(x)
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title 




