#!/usr/bin/python


from __future__ import division

import os
import re
import sys
import pysam
import numpy
import logging
import subprocess

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

CSB3 = 'GGGGTTGGTGT|ACACCAACCCC|CCCCAACCACA|TGTGGTTGGGG'
CSB1 = 'GGGCGTGCA|TGCACGCCC'
CSB1to3 = 'GGGCGTGCA.*GGGGTTGGTGT|TGCACGCCC.*ACACCAACCCC'
MQ = 20
Cigar = '125M'
Samflags = [81, 83, 161, 163, 97, 99, 145, 147]


bamfile = sys.argv[1]
output1 = bamfile + ".stats.out.1"
output2 = bamfile + ".stats.out.2"

def pc(part, whole):
  return 100 * float(part)/float(whole)

N=0
N_mapped=0
N_properpair=0
N_total_MQ20 = 0
N_MQ20=0
#CSB3
N_CSB3=0
N_CSB3_mapped=0
N_CSB3_mapped_pm=0
N_CSB3_mapped_pp=0
N_CSB3_mapped_MQ20=0
N_CSB3_mapped_ppMQ20=0
#CSB1
N_CSB1=0
N_CSB1_mapped=0
N_CSB1_mapped_pp=0
N_CSB1_mapped_MQ20=0
N_CSB1_mapped_ppMQ20=0
#CSB1to3
N_CSB1to3=0
N_CSB1to3_mapped=0
N_CSB1to3_mapped_pp=0
N_CSB1to3_mapped_MQ20=0
N_CSB1to3_mapped_ppMQ20=0


samfile=pysam.AlignmentFile(bamfile, "rb")
outfile=samfile.header['SQ']
    
for ref in xrange(0,len(outfile)):
      outfile[ref]['Nmapped']=0
      outfile[ref]['NMQ20']=0
      outfile[ref]['Nproperpair']=0
      outfile[ref]['NCSB3']=0
      outfile[ref]['NCSB3pm']=0
      outfile[ref]['NCSB3pp']=0
      

sys.stderr.write('Estimating read counts.\n')
for read in samfile.fetch(until_eof=True):
      N = N+1
      if re.findall(CSB3, str(read.seq)):
        N_CSB3 = N_CSB3 + 1
      if re.findall(CSB1, str(read.seq)):
        N_CSB1 = N_CSB1 + 1
      if re.findall(CSB1to3, str(read.seq)):
        N_CSB1to3 = N_CSB1to3 + 1
      if not read.is_unmapped:
        N_mapped = N_mapped+1
        outfile[read.reference_id]['Nmapped'] = outfile[read.reference_id]['Nmapped']+1
        if read.mapping_quality >= MQ:
          N_MQ20 = N_MQ20+1
          outfile[read.reference_id]['NMQ20'] = outfile[read.reference_id]['NMQ20']+1
        if read.flag in Samflags:
          N_properpair = N_properpair+1
          outfile[read.reference_id]['Nproperpair'] = outfile[read.reference_id]['Nproperpair']+1
        
        # Counting CSB3 reads
        if re.findall(CSB3, str(read.seq)):
          N_CSB3_mapped = N_CSB3_mapped+1
          outfile[read.reference_id]['NCSB3'] = outfile[read.reference_id]['NCSB3']+1
        if re.findall(CSB3, str(read.seq)) and read.flag in Samflags: # paired 
          N_CSB3_mapped_pp = N_CSB3_mapped_pp+1
          outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1
        if re.findall(CSB3, str(read.seq)) and read.mapping_quality >= MQ: #high mapping quality
          N_CSB3_mapped_MQ20 = N_CSB3_mapped_MQ20+1
        if re.findall(CSB3, str(read.seq)) and read.mapping_quality >= MQ and read.flag in Samflags: # paired && MQ20
          N_CSB3_mapped_ppMQ20 = N_CSB3_mapped_ppMQ20+1
          #outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1

        # Counting CSB1 reads 
        if re.findall(CSB1, str(read.seq)):
          N_CSB1_mapped = N_CSB1_mapped+1
        if re.findall(CSB1, str(read.seq)) and read.flag in Samflags: # paired 
          N_CSB1_mapped_pp = N_CSB1_mapped_pp+1
          #outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1
        if re.findall(CSB1, str(read.seq)) and read.mapping_quality >= MQ: #high mapping quality
          N_CSB1_mapped_MQ20 = N_CSB1_mapped_MQ20+1
        if re.findall(CSB1, str(read.seq)) and read.mapping_quality >= MQ and read.flag in Samflags: # paired && MQ20
          N_CSB1_mapped_ppMQ20 = N_CSB1_mapped_ppMQ20+1
          #outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1



        # Counting CSB1 to CSB3 reads 
        if re.findall(CSB1to3, str(read.seq)):
          N_CSB1to3_mapped = N_CSB1to3_mapped+1
        if re.findall(CSB1to3, str(read.seq)) and read.flag in Samflags: # paired 
          N_CSB1to3_mapped_pp = N_CSB1to3_mapped_pp+1
          #outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1
        if re.findall(CSB1to3, str(read.seq)) and read.mapping_quality >= MQ: #high mapping quality
          N_CSB1to3_mapped_MQ20 = N_CSB1to3_mapped_MQ20+1
        if re.findall(CSB1to3, str(read.seq)) and read.mapping_quality >= MQ and read.flag in Samflags: # paired && MQ20
          N_CSB1to3_mapped_ppMQ20 = N_CSB1to3_mapped_ppMQ20+1
          #outfile[read.reference_id]['NCSB3pp'] = outfile[read.reference_id]['NCSB3pp']+1

#Doesn't work? Always gives 0
#        if re.findall(CSB3, str(read.seq)) and read.cigarstring == Cigar:
#          N_CSB3_mapped_pm = N_CSB3_mapped_pm+1
#          outfile[read.reference_id]['NCSB3pm'] = outfile[read.reference_id]['NCSB3pm']+1


samfile.close()
samfile=pysam.AlignmentFile(bamfile, "rb")
    
with open(output1, 'w') as f:
      f.write("Total_mapped: %s %s %s\n" % (N, N_mapped, pc(N_mapped, N)))
      f.write("MQ>20: %s %s %s\n" % (N_mapped, N_MQ20, pc(N_MQ20, N_mapped)))
      f.write("Paired: %s %s %s\n" % (N_mapped, N_properpair, pc(N_properpair, N_mapped)))
# CSB3 out
      f.write("CSB3_ofTotal: %s %s %s\n" % (N, N_CSB3, pc(N_CSB3, N)))
      f.write("CSB3_mapped: %s %s %s\n" % (N_CSB3, N_CSB3_mapped, pc(N_CSB3_mapped, N_CSB3)))
      f.write("CSB3_paired: %s %s %s\n" % (N_CSB3, N_CSB3_mapped_pp, pc(N_CSB3_mapped_pp, N_CSB3)))
      f.write("CSB3_MQ20: %s %s %s\n" % (N_CSB3, N_CSB3_mapped_MQ20, pc(N_CSB3_mapped_MQ20, N_CSB3)))
      f.write("CSB3_ppMQ20: %s %s %s\n" % (N_CSB3, N_CSB3_mapped_ppMQ20, pc(N_CSB3_mapped_ppMQ20, N_CSB3)))
#      f.write("Number of perfectly matched CSB3 reads: %s\n" % N_CSB3_mapped_pm)
# CSB1 out
      f.write("CSB1_mapped: %s %s %s\n" % (N_CSB1, N_CSB1_mapped, pc(N_CSB1_mapped, N_CSB1)))
      f.write("CSB1_paired: %s %s %s\n" % (N_CSB1, N_CSB1_mapped_pp, pc(N_CSB1_mapped_pp, N_CSB1)))
      f.write("CSB1_MQ20: %s %s %s\n" % (N_CSB1, N_CSB1_mapped_MQ20, pc(N_CSB1_mapped_MQ20, N_CSB1)))
      f.write("CSB1_ppMQ20: %s %s %s\n" % (N_CSB1, N_CSB1_mapped_ppMQ20, pc(N_CSB1_mapped_ppMQ20, N_CSB1)))
# CSB1to3 out
      f.write("CSB1to3_mapped: %s %s %s\n" % (N_CSB1to3, N_CSB1to3_mapped, pc(N_CSB1to3_mapped, N_CSB1to3)))
      f.write("CSB1to3_paired: %s %s %s\n" % (N_CSB1to3, N_CSB1to3_mapped_pp, pc(N_CSB1to3_mapped_pp, N_CSB1to3)))
      f.write("CSB1to3_MQ20: %s %s %s\n" % (N_CSB1to3, N_CSB1to3_mapped_MQ20, pc(N_CSB1to3_mapped_MQ20, N_CSB1to3)))
      f.write("CSB1to3_ppMQ20: %s %s %s\n" % (N_CSB1to3, N_CSB1to3_mapped_ppMQ20, pc(N_CSB1to3_mapped_ppMQ20, N_CSB1to3)))
     
sys.stderr.write('Estimating read depths.\n')
    
for contig in xrange(0, len(outfile)):
      start_pos = 0
#      break_pos = outfile[contig]['LN']
      Y = list()
#      Z = 0
      for pileup in samfile.pileup(outfile[contig]['SN'], max_depth = 5000000):
        while pileup.pos != start_pos:
          Y.append(0)
          start_pos = start_pos+1
#        if pileup.pos == break_pos:
#          for pread in pileup.pileups:
#            if pread.alignment.cigarstring == self.cigar:
#              Z=Z+1
              #pread.alignment.reference_start, pread.alignment.reference_end
        Y.append(pileup.n)
        start_pos = start_pos+1
      
      try:
        outfile[contig]['meandepth'] = numpy.mean(Y)
        outfile[contig]['mediandepth'] = numpy.median(Y)
        outfile[contig]['mindepth'] = numpy.min(Y)
        outfile[contig]['maxdepth'] = numpy.max(Y)
#        outfile[contig]['breakdepth'] = Z
      except ValueError:
        sys.stderr.write('WARNING: contig %s has zero read depth.\n' % (outfile[contig]['SN']))

samfile.close()
    
with open(output2, 'w') as f:
      f.write("SN, LN, Nmapped, Nmq20, Npp, NCSB3, NCSB3pm, NCSB3pp, meandepth, mediandepth, mindepth, maxdepth\n")
      for item in outfile:
        try:
          f.write("%s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s\n" % ( \
            item['SN'], \
            item['LN'], \
            item['Nmapped'], \
            item['NMQ20'], \
            item['Nproperpair'], \
            item['NCSB3'], \
            item['NCSB3pm'], \
            item['NCSB3pp'], \
            round(item['meandepth']), \
            item['mediandepth'], \
            item['mindepth'], \
            item['maxdepth'])
            )
        except KeyError:
          sys.stderr.write('WARNING: contig %s has zero read depth and was not included in output.\n' % item['SN'])
    
sys.stderr.write('Overal read counts were written to %s\n' % (os.path.abspath(output1)))
sys.stderr.write('Contig read counts and depths were written to %s\n' % (os.path.abspath(output2)))
