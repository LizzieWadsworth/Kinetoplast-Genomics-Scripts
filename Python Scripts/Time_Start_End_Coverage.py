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

fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
			plt.scatter(y[0], y[1]) 
title = 'Start and end coverage for all mOs, all replicates' 
plt.title(title)
figname = 'StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Individual replicates
Reps = ['A', 'B', 'C']
for rp in Reps:
	fig = plt.figure()
	ax = plt.axes()
	plt.style.use('Solarize_Light2')
	ax.set_facecolor('white')
	plt.ylabel('End Coverage')
	plt.xlabel('Start Coverage')
	for mini in mOs:
		end_cov = []	
		for item in SNPdict.keys():
			if mini in item and rp in item: 
				rep=item[-1] # replicate 		
				coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x 	value
				x, y = zip(*coords)
				start_cov = y[0]
				end_cov.append(y[1])
				plt.scatter(y[0], y[1]) 
	title = 'Start and end coverage for all mOs, replicate ' + rp 
	plt.title(title)
	figname = rp + '_StartvEnd.Cov.png'
	plt.savefig(figname, bbox_inches='tight')
	plt.close() #closes figure for that title

# Just for minicircles starting < 5
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
			if float(y[0]) <= 5:
				plt.scatter(y[0], y[1]) 
title = 'Start and end coverage for all mOs starting <=5 copies, all replicates' 
plt.title(title)
figname = 'Lt5_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Just for minicircles starting < 10
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
			if float(y[0]) <= 10:
				plt.scatter(y[0], y[1]) 
title = 'Start and end coverage for all mOs starting <=5 copies, all replicates' 
plt.title(title)
figname = 'Lt10_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, with error bar of upper and lower y
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
		
	x1 = start_cov
	y1 = mean(end_cov)
	#plt.scatter(x, y)
	ymin = min(end_cov)
	ymax = max(end_cov)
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
title = 'Start and average end coverage for all mOs' 
plt.title(title)
figname = 'Average_all_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, with error bar of upper and lower y, for start cov <= 5
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
		
	x1 = start_cov
	y1 = mean(end_cov)
	#plt.scatter(x, y)
	ymin = min(end_cov)
	ymax = max(end_cov)
	ytop = ymax - y1
	ybot = y1 - ymin
	if float(x1) <= 5:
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
title = 'Average coverage for all mOs start <= 5 copies/network' 
plt.title(title)
figname = 'Lt5_Average_all_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, with error bar of upper and lower y, for start cov <= 10
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
		
	x1 = start_cov
	y1 = mean(end_cov)
	#plt.scatter(x, y)
	ymin = min(end_cov)
	ymax = max(end_cov)
	ytop = ymax - y1
	ybot = y1 - ymin
	if float(x1) <= 10:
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
title = 'Average coverage for all mOs start <= 10 copies/network' 
plt.title(title)
figname = 'Lt10_Average_all_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# Average, with error bar of upper and lower y, for start cov <= 2
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('End Coverage')
plt.xlabel('Start Coverage')
xlist = []
ylist = []
yup = []
ybo = []
for mini in mOs:
	end_cov = []	
	for item in SNPdict.keys():
		if mini in item: 
			rep=item[-1] # replicate 		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			start_cov = y[0]
			end_cov.append(y[1])
		
	x1 = start_cov
	y1 = mean(end_cov)
	#plt.scatter(x, y)
	ymin = min(end_cov)
	ymax = max(end_cov)
	ytop = ymax - y1
	ybot = y1 - ymin
	if float(x1) <= 2:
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
title = 'Average coverage for all mOs start <= 2 copies/network' 
plt.title(title)
figname = 'Lt2_Average_all_StartvEnd.Cov.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title


