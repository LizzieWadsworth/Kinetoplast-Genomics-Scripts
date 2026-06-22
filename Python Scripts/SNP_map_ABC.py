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
	regex = '.*T([0-9]*)(.?).SNPs.frq'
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
			SNP = x[1]
			Prop = int(float(x[5])*100)
			#print('{} has SNP {} at proportion {}\n'.format(mO, SNP, Prop))
			if time == 0:	
				# separate SNP entry for all 3 replicates for T0		
				SNPkey = mO + '_' + SNP + '_A'
				SNPdict[SNPkey].append([time, Prop])

				SNPkey = mO + '_' + SNP + '_B'
				SNPdict[SNPkey].append([time, Prop])

				SNPkey = mO + '_' + SNP + '_C'
				SNPdict[SNPkey].append([time, Prop])
			#print('{}\n'.format(SNPkey))
			else: 
				if replicate == '':
					print('No replicate for {}\n'.format(item))				
				SNPkey = mO + '_' + SNP + '_' + replicate
				SNPdict[SNPkey].append([time, Prop])
	f.close()


for mini in mOs:
	names = []	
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
			rep=item[-1] # replicate 
			for time in reptimes[rep]:
				if time not in x1:
					SNPdict[item].append([time, 0]) # adds 0 to any timepoint missing SNP for that replicate (not all timepoints samples for all replicates)		
			coords = sorted(SNPdict[item], key=itemgetter(0)) # sort based on x value
			x, y = zip(*coords)
			rm = mini + '_'
			lab = item.replace(rm,'')[:-2]
			names.append(lab)
			plt.plot(x, y, linestyle=linsty(rep), label = lab)
	ax = fig.gca()
	#recolour like-SNPs
	col='b'
	for i, p in enumerate(ax.get_lines()):
		if p.get_label() in names[:i]:
			idx = names.index(p.get_label())
			p.set_c(ax.get_lines()[idx].get_c())
			col=ax.get_lines()[idx].get_c() # saving colour for leg2
			p.set_label('_' + p.get_label())
	# change all linestyles in legend to full
	handles, labels = ax.get_legend_handles_labels()
	ls = []
	for h in handles:
		col=h.get_c()
		lab=h.get_label()
		lline = mlines.Line2D([], [], color=col, linestyle='-', label=lab)
		ls.append(lline)
	#for h in handles: 
	#	h.set_linestyle("-")
	plt.xticks(x)
	#save first legend
	leg1 = ax.legend(ls, labels, bbox_to_anchor=(1.04,1), loc = "upper left")
	# plot linestyles for replicates
	A_line = mlines.Line2D([], [], color='k', linestyle=linsty('A'), label='A')
	B_line = mlines.Line2D([], [], color='k', linestyle=linsty('B'), label='B')
	C_line = mlines.Line2D([], [], color='k', linestyle=linsty('C'), label='C')
	#get second legend, readd first legend
	leg2 = ax.legend(handles=[A_line, B_line, C_line], bbox_to_anchor=(1.04,1), loc='lower left')
	ax.add_artist(leg1)
	title = 'SNPs for ' + mini + ', All replicates' 
	plt.title(title)
	figname = mini + '.SNPs.png'
	plt.savefig(figname, bbox_inches='tight')
	plt.close() #closes figure for that title


#for item in mOs:
#	print(item)




