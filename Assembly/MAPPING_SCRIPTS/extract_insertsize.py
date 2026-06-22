#!/usr/bin/python


from __future__ import division

import os
import re
import sys
import pysam
import numpy
import logging
import subprocess
import statistics
import matplotlib.pyplot as plt


from Bio import SeqIO
from Bio.SeqRecord import SeqRecord



bamfile = sys.argv[1]
output1 = sys.argv[2]
inserts = []


samfile=pysam.AlignmentFile(bamfile, "rb")
for read in samfile.fetch(until_eof=True):
	isize=abs(read.tlen)
	if isize > 0:
		inserts.append(isize)      
	# find mean and standard deiviation 
	# plot inserts

samfile.close()

insert_sizes_file = output1 + "_inserts.list"
with open(insert_sizes_file, 'w') as f:
	for item in inserts:
      		f.write("%s\n" % item)
f.close()
    
# print mean and stats
stats_file = output1 + "_stats.txt"
mean = statistics.mean(inserts)
median = statistics.median(inserts)
dev = statistics.stdev(inserts)

with open(stats_file, 'w') as f2: 
	f2.write("The insert size average is %s with a stdev of %s\n" % (mean, dev))
	f2.write("The median insert size is %s\n" % median)
f2.close

# plot as a distribution of insert sizes 

fig, ax = plt.subplots()
ax.hist(inserts, bins = 20)
ax.set_title("Insert size of paired end reads")
ax.set_xlabel('insert size')
ax.set_ylabel('frequency')
png_file = output1 + ".png"
plt.savefig(png_file)
