#! /usr/bin/python 

import sys 
import re 

contigfile = sys.argv[1]
file = open(contigfile, 'r')

def complement(sequence):
	complement = {'A':'T','C':'G','G':'C','T':'A', '-':'-'}
	return "".join([complement.get(nt.upper(), '') for nt in sequence])

csb3_rev_comp  = re.compile(r'ACACCAACCCC|ACACTAACCCC')
csb3 =           re.compile(r'GGGGTTGGTGT|GGGGTTAGTGT')
csb3_comp =      re.compile(r'CCCCAACCACA|CCCCAATCACA')
csb3_rev =       re.compile(r'TGTGGTTGGGG|TGTGATTGGGG')

csb1_rev_comp  = re.compile(r'TGCACGCCC')
csb1 =           re.compile(r'GGGCGTGCA')
csb1_comp =      re.compile(r'CCCGCACGT')
csb1_rev =       re.compile(r'ACGTGCGGG')


currentseq = ''
seq = ''
contig = 0

for line in file:
	if re.match('^$',line): 
		if currentseq != '':
			print currentseq 
			# figure out orientation of the minicircle and put them all in the same direction && sense
			if re.findall(csb1, seq):
				senseseq = seq
			elif re.findall(csb1_rev, seq):
				senseseq = seq[::-1]
			elif re.findall(csb1_rev_comp, seq):
				senseseq = complement(seq[::-1])
			elif re.findall(csb1_comp, seq): 
				senseseq = complement(seq)
			else: # if not found - likely that CSB3 is cut over the start/end of the read. Move first 50bp to end of read and try again
				seq_adj = seq[50:]+seq[:50]
				if re.findall(csb1, seq_adj):
                                	senseseq = seq_adj
                        	elif re.findall(csb1_rev, seq_adj):
                                	senseseq = seq_adj[::-1]
                        	elif re.findall(csb1_rev_comp, seq_adj):
                                	senseseq = complement(seq_adj[::-1])
                        	elif re.findall(csb1_comp, seq_adj):
                                	senseseq = complement(seq_adj)
                        	else:
					sys.stderr.write("# ERROR NO CSB1 FOUND for " + currentseq + "\n")
					sys.stderr.write(currentseq+"\n"+seq+"\n")
					break
			#now put CSB1 (the CSB1 before CSB3) at the start of the sequence
			matches=tuple(re.finditer(csb1, senseseq))
			#print len(matches)
			if len(matches) > 1: # Where there's 2 CSB1s, pick closest to CSB3
				match_csb3=re.search(csb3, senseseq)
				try: 
					csb3_coordinate=match_csb3.span()[0]
				except AttributeError:
					tempseq = senseseq[50:]+senseseq[:50]
					match_csb3=re.search(csb3, tempseq)
					csb3_coordinate=match_csb3.span()[0]
				first_csb1 = matches[0].span()[0]
				second_csb1 = matches[1].span()[0]
				if csb3_coordinate >  second_csb1:
					chop = second_csb1
				elif csb3_coordinate < first_csb1:
					chop = second_csb1
				else:
					chop = first_csb1
			else:
				chop = matches[0].span()[0]
			#print senseseq
			print senseseq[chop:]+senseseq[:chop] #minicircle sequence orientated
		contig = 0
		currentseq = ''
		seq = ''
		continue
	elif 'Contig1' in line:
		currentseq = '>'+contigfile.replace("chop/", "").replace(".chp.cap.ace","")+"_"+line.strip().replace(" ","_")
		#print currentseq
		contig = 1
	elif re.match('[A-Z]',line) and contig == 1: 
		seq = seq+line.strip()
		#print seq
