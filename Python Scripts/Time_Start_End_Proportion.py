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

with open(SNP_file_list) as f:
	for line in f:
		SNP_files.append(line.strip())
f.close()

replicate = 'X'

reptimes = defaultdict(list)
reptimes['A'].append(0)
reptimes['B'].append(0)
reptimes['C'].append(0)
time0_num = 0
A_num = 0 #only looking at 1x timepoint
B_num = 0
C_num = 0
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
				time0_num += Cov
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
				if replicate == 'A':
					A_num += Cov
				elif replicate == 'B':
					B_num += Cov
				elif replicate == 'C':
					C_num += Cov
	f.close()

fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End % of minis')
plt.xlabel('Start % of minis')
#plt.xlim(0, 5)
#plt.ylim(0, 5)
for mini in mOs:
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = float(y[0])
			start_prop = (start_cov / time0_num) * 100
			end_cov = float(y[1])
			if rep == 'A':
				end_prop = (end_cov / A_num) * 100
				plt.scatter(start_prop, end_prop)
			elif rep == 'B':
				end_prop = (end_cov / B_num) * 100
				plt.scatter(start_prop, end_prop)
			elif rep == 'C':
				end_prop = (end_cov / C_num) * 100
				plt.scatter(start_prop, end_prop)
title = 'Start and end % minicircle proportion' 
plt.title(title)
figname = 'StartvEnd.Prop.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title


# Average, with error bar of upper and lower y
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End % of minis')
plt.xlabel('Start % of minis')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	eps = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = float(y[0])
			start_prop = (start_cov / time0_num) * 100
			end_cov = float(y[1])
			if rep == 'A':
				end_prop = (end_cov / A_num) * 100
				eps.append(end_prop)
			elif rep == 'B':
				end_prop = (end_cov / B_num) * 100
				eps.append(end_prop)
			elif rep == 'C':
				end_prop = (end_cov / C_num) * 100
				eps.append(end_prop)
		
	x1 = start_prop
	y1 = mean(eps)
	#plt.scatter(x, y)
	ymin = min(eps)
	ymax = max(eps)
	ytop = ymax - y1
	ybot = y1 - ymin
	xlist.append(x1)
	ylist.append(y1)
	yup.append(ytop)
	ybo.append(ybot)

x = np.asarray(xlist)
y = np.asarray(ylist)
error = [np.asarray(ybo), np.asarray(yup)]
ax.errorbar(x, y, yerr=error, c='green', fmt = 'o', ecolor='lightgrey', elinewidth = 2, capsize=0)
#for x1, y1 in zip(x,y):
#	ax.scatter(x1, y1, alpha = 1, edgecolors = 'face')
title = 'Start and end % minicircle proportion' 
plt.title(title)
figname = 'Average_all_StartvEnd.Prop.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, start cov <= 0.2
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End % of minis')
plt.xlabel('Start % of minis')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	eps = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = float(y[0])
			start_prop = (start_cov / time0_num) * 100
			end_cov = float(y[1])
			if rep == 'A':
				end_prop = (end_cov / A_num) * 100
				eps.append(end_prop)
			elif rep == 'B':
				end_prop = (end_cov / B_num) * 100
				eps.append(end_prop)
			elif rep == 'C':
				end_prop = (end_cov / C_num) * 100
				eps.append(end_prop)
		
	x1 = start_prop
	y1 = mean(eps)
	#plt.scatter(x, y)
	ymin = min(eps)
	ymax = max(eps)
	ytop = ymax - y1
	ybot = y1 - ymin
	if x1 <= 0.2:
		xlist.append(x1)
		ylist.append(y1)
		yup.append(ytop)
		ybo.append(ybot)

x = np.asarray(xlist)
y = np.asarray(ylist)
error = [np.asarray(ybo), np.asarray(yup)]
ax.errorbar(x, y, yerr=error, c='green', fmt = 'o', ecolor='lightgrey', elinewidth = 2, capsize=0)
#for x1, y1 in zip(x,y):
#	ax.scatter(x1, y1, alpha = 1, edgecolors = 'face')
title = 'Start and end % minicircle proportion, Start <= 0.2' 
plt.title(title)
figname = 'Lt0.2_Average_all_StartvEnd.Prop.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, start cov <= 0.1
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End % of minis')
plt.xlabel('Start % of minis')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	eps = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = float(y[0])
			start_prop = (start_cov / time0_num) * 100
			end_cov = float(y[1])
			if rep == 'A':
				end_prop = (end_cov / A_num) * 100
				eps.append(end_prop)
			elif rep == 'B':
				end_prop = (end_cov / B_num) * 100
				eps.append(end_prop)
			elif rep == 'C':
				end_prop = (end_cov / C_num) * 100
				eps.append(end_prop)
		
	x1 = start_prop
	y1 = mean(eps)
	#plt.scatter(x, y)
	ymin = min(eps)
	ymax = max(eps)
	ytop = ymax - y1
	ybot = y1 - ymin
	if x1 <= 0.1:
		xlist.append(x1)
		ylist.append(y1)
		yup.append(ytop)
		ybo.append(ybot)

x = np.asarray(xlist)
y = np.asarray(ylist)
error = [np.asarray(ybo), np.asarray(yup)]
ax.errorbar(x, y, yerr=error, c='green', fmt = 'o', ecolor='lightgrey', elinewidth = 2, capsize=0)
#for x1, y1 in zip(x,y):
#	ax.scatter(x1, y1, alpha = 1, edgecolors = 'face')
title = 'Start and end % minicircle proportion, Start <= 0.1' 
plt.title(title)
figname = 'Lt0.1_Average_all_StartvEnd.Prop.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

