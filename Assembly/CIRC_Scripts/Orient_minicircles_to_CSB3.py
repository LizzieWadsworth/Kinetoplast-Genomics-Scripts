#! /usr/bin/python 

import sys 
import re 

contigfile = sys.argv[1]
file = open(contigfile, 'r')

def complement(sequence):
	complement = {'A':'T','C':'G','G':'C','T':'A', '-':'-'}
	return "".join([complement.get(nt.upper(), '') for nt in sequence])

csb3_rev_comp  = re.compile(r'ACACCAACCCC|ACATCAACCCC')
csb3 =           re.compile(r'GGGGTTGGTGT|GGGGTTGATGT')
csb3_comp =      re.compile(r'CCCCAACCACA|CCCCAACTACA')
csb3_rev =       re.compile(r'TGTGGTTGGGG|TGTAGTTGGGG')

csb1_rev_comp  = re.compile(r'TGCACGCCC')
csb1 =           re.compile(r'GGGCGTGCA|GGGCGTGTA')
csb1_comp =      re.compile(r'CCCGCACGT')
csb1_rev =       re.compile(r'ACGTGCGGG')


currentseq = ''
seq = ''
contig = 0

for line in file:
	if '>' in line:
		currentseq = line.strip()
	else: 
			seq = line.strip()
			# figure out orientation of the minicircle and put them all in the same direction && sense
			if re.findall(csb3, seq):
				senseseq = seq
			elif re.findall(csb3_rev, seq):
				senseseq = seq[::-1]
			elif re.findall(csb3_rev_comp, seq):
				senseseq = complement(seq[::-1])
			elif re.findall(csb3_comp, seq): 
				senseseq = complement(seq)
			else: # if not found - likely that CSB3 is cut over the start/end of the read. Move first 50bp to end of read and try again
				seq_adj = seq[50:]+seq[:50]
				if re.findall(csb3, seq_adj):
                                	senseseq = seq_adj
                        	elif re.findall(csb3_rev, seq_adj):
                                	senseseq = seq_adj[::-1]
                        	elif re.findall(csb3_rev_comp, seq_adj):
                                	senseseq = complement(seq_adj[::-1])
                        	elif re.findall(csb3_comp, seq_adj):
                                	senseseq = complement(seq_adj)
                        	else:
					sys.stderr.write("# ERROR NO CSB3 FOUND for " + currentseq + "\n")
					sys.stderr.write(currentseq+"\n"+seq+"\n")
					continue
			#now put CSB1 (the CSB1 before CSB3) at the start of the sequence
			#matches=tuple(re.finditer(csb1, senseseq))
			match_csb3=re.search(csb3, senseseq)
			chop=match_csb3.span()[0] - 75
			#print len(matches)
			#if len(matches) > 1: # Where there's 2 CSB1s, pick closest to CSB3
			#	match_csb3=re.search(csb3, senseseq)
			#	try: 
			#		csb3_coordinate=match_csb3.span()[0]
			#	except AttributeError:
			#		tempseq = senseseq[50:]+senseseq[:50]
			#		match_csb3=re.search(csb3, tempseq)
			#		csb3_coordinate=match_csb3.span()[0]
			#	first_csb1 = matches[0].span()[0]
			#	second_csb1 = matches[1].span()[0]
			#	if csb3_coordinate >  second_csb1:
			#		chop = second_csb1
			#	elif csb3_coordinate < first_csb1:
			#		chop = second_csb1
			#	else:
			#		chop = first_csb1
			#else:
			#	chop = matches[0].span()[0]
			print currentseq
			print senseseq[chop:]+senseseq[:chop] #minicircle sequence orientated
