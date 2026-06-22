#!/usr/bin/python3

import sys
import re 
from collections import defaultdict
import matplotlib.pyplot as plt
import numpy as np
from operator import itemgetter
from statistics import mean
import matplotlib.lines as mlines

SNP_file_list = sys.argv[1]
SNP_files = []
mOs = []
Timepoints = []

C386 = defaultdict(list) # 386 crosses
C927 = defaultdict(list) # 927 crosses

with open(SNP_file_list) as f:
	for line in f:
		SNP_files.append(line.strip())
f.close()

replicate = ''

S_386 = ['BSF_386_Parent', 'BSF_H196', 'BSF_H34', 'PCF_247_Parent', 'PCF_386_Parent', 'PCF_H384', 'PCF_H387']
S_927 = ['PCF_H71', 'PCF_H87', 'PCF_247_Parent', 'PCF_927_Parent']

t_cov = {}
for item in SNP_files:
	totalcov = 0
	covfile = item + '.mO_copynumber'
	with open(covfile, 'r') as f:
		for line in f: 
			x = line.split()
			mO = x[0]
			if mO not in mOs:
				mOs.append(mO)
			Cov = float(x[1])
			totalcov += Cov
			if item in S_386:
				C386[mO].append([item, Cov])
			if item in S_927:
				C927[mO].append([item, Cov])
	t_cov[item] = totalcov
	f.close()
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Minicircles per 30 maxicircles')
plt.xlabel('Samples')
for item in t_cov.keys():
	plt.bar(item, t_cov[item])
title = 'Total minicircle number/30 maxicircles'  
plt.title(title)
figname = 'mini_no.png'
plt.xticks(rotation='vertical')
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

cs = ['olive', 'yellowgreen', 'greenyellow', 'forestgreen', 'darkgreen', 'darkcyan']

# parents vs 386 hybrids all
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid coverage')
plt.xlabel('Parent coverage')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "H" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 1: # if only in one parent, add 0 so average is half
		parent_vals.append(int(0))
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = '247x386 Cross: \nCoverage in parents vs hybrids'  
plt.title(title)
figname = 'C386_ALL_AV_Parents_Hybrids.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrids all -- for BSP poster
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Average Hybrid copynumber')
plt.xlabel('Average Parent copynumber')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "H" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 1: # if only in one parent, add 0 so average is half
		parent_vals.append(int(0))
	if len(hybrid_vals) > 1 and len(hybrid_vals) < 4: # if < 4 hybrids, add 0 for others
		x = len(hybrid_vals)
		while x < 4:		
			hybrid_vals.append(int(0))
			x += 1
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, loc = "upper right")
title = 'Minicircle copy number per network\nin Hybrids v Parents'  
plt.title(title)
figname = 'BSP_poster.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrids BSF_only
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid coverage')
plt.xlabel('Parent coverage')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "BSF_H" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 1: # if only in one parent, add 0 so average is half
		parent_vals.append(int(0))
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("Hybrids = 0, {}, Hybrid vals {}".format(parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
	#ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = '247x386 Cross BSF: \nCoverage in parents vs hybrids'  
plt.title(title)
figname = '386_BSF_only.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrid 196
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid minicircle copynumber')
plt.xlabel('Parent minicircle copynumber')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "196" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = 'Minicircle copynumber\n Parents vs. Hybrid 196'  
plt.title(title)
figname = 'H196.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrid 34
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid minicircle copynumber')
plt.xlabel('Parent minicircle copynumber')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "34" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = 'Minicircle copynumber\n Parents vs. Hybrid 34'  
plt.title(title)
figname = 'H34.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrid 384
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid minicircle copynumber')
plt.xlabel('Parent minicircle copynumber')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1 and "PCF" in x1:
			parent_vals.append(y1)
		elif "384" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = 'Minicircle copynumber\n Parents vs. Hybrid 384'  
plt.title(title)
figname = 'H384.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 386 hybrid 387
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid minicircle copynumber')
plt.xlabel('Parent minicircle copynumber')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C386[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1 and "PCF" in x1:
			parent_vals.append(y1)
		elif "387" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("{} Hybrids = 0, Parents {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = 'Minicircle copynumber\n Parents vs. Hybrid 387'  
plt.title(title)
figname = 'H387.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title

# parents vs 927 hybrids all
fig = plt.figure()
ax = plt.axes()
plt.style.use('Solarize_Light2')
ax.set_facecolor('white')
plt.ylabel('Hybrid coverage')
plt.xlabel('Parent coverage')
for mini in mOs:	
	#plt.ylim(0,100)
	parent_vals = []
	hybrid_vals = []
	#x, y = zip(*C386[mini])
	for x1, y1 in C927[mini]:
		#print("{} {} {}".format(mini, x1, y1))
		if "Parent" in x1:
			parent_vals.append(y1)
		elif "H" in x1:
			hybrid_vals.append(y1)
	if len(parent_vals) == 0 and len(hybrid_vals) == 0:
		continue 
	elif len(parent_vals) == 0:
		#print("{} Parents = 0, {}, Hybrid vals {}".format(mini, parent_vals, hybrid_vals))
		p = 0
		h = mean(hybrid_vals)
		if mini == "Mating_95ID_minis_1360":
			continue
		else:
			plt.scatter(p, h, color='violet')
	elif len(hybrid_vals) == 0:
		#print("Hybrids = 0, {}, Hybrid vals {}".format(parent_vals, hybrid_vals))
		p = mean(parent_vals)
		h = 0
		plt.scatter(p, h, color='gold')
	else:
		p = mean(parent_vals)
		h = mean(hybrid_vals)
		plt.scatter(p, h, color='green')
	#sys.exit() 	
	#plt.bar(x, y, color=cs)
	#plt.xticks(x)	
	#ax.legend(bbox_to_anchor=(1.04,1), loc = "upper left")
line1 = mlines.Line2D(range(1), range(1), color="gold", marker='o', linewidth=0, markersize=10, markerfacecolor="gold")
line2 = mlines.Line2D(range(1), range(1), color="violet", marker='o',linewidth=0, markersize=10, markerfacecolor="violet")
line3 = mlines.Line2D(range(1), range(1), color="green", marker='o',linewidth=0, markersize=10, markerfacecolor="green")
plt.legend((line1,line2,line3),('Parent only','Hybrid only', 'Both'),numpoints=1, bbox_to_anchor=(1.04,1), loc = "upper left")
title = '247x927: \nCoverage in parents vs hybrids'  
plt.title(title)
figname = '927.png'
plt.savefig(figname, bbox_inches='tight')
plt.close() #closes figure for that title


