#! /usr/bin/python

######################################################
##                                                  ##
##        Only works roughly on output gff files!   ##
##                                                  ##
######################################################


# want to include anchor w/ 1 internal mismatch 
# only for when no other anchor is available??


import sys 
import regex
import re	
sys.stdout.flush()


pipes = []
dna_length = []
headers = []
coordinates1 = []
grna = []
gene = []
db_seq = []
pipe_col = []


def percent(pipes_cols):
	matches = pipes_cols.count(':') + pipes_cols.count('|')	
	len_seq = len(pipes_cols)
	pc = round(float(matches)/float(len_seq)*100)
	#print "Calcs:",pipes_cols, matches, len_seq, pc		 
	return pc

pattern =  re.compile(r'\||:|\.')
gaps=re.compile(r'-')

#pipe in the alignment and split the required lines into lists 
for line in sys.stdin:
	if '#' in line: continue
	elif '$' in line: continue
	else:
		f = line.split()
		#if f[0] != 0:
		#	f[0] = "New_string"
		#	print line, f[0]
		#	break
		#	print "C2 is ", f[4], "and PC is ", f[5]
		#	print line 
		#	break 
		#mRNA = (f[10])[5:] #extract mRNA from gff line 
		info = re.search('ID=(.*);>Alignment=<Font Face="Courier New">(.*) mRNA<br>(.*)<br>(.*) gRNA', line)
		head = info.group(1)		
		mRNA = info.group(2)		
		pipes = info.group(3)
		gRNA = info.group(4)
		#print mRNA, pipes, gRNA
		anchor = '||||||' # arbitrary anchor
		ach_p_mis = ['||||.|', '|||.||', '||.|||', '|.||||', '||||:|', '|||:||', '||:|||', '|:||||']  
		#m = regex.findall("(\|\|\|\|\|\|){s<=1}", pipes)
		#print m
		try: 
			x = pipes.rindex(anchor)
			#print "you got it", x, "wrong :( "
		except ValueError:
			patternends = []
			for item in ach_p_mis: 
				try:
					patternends.append(pipes.rindex(item))
					#print "#No anchor found in seq", head, pipes
				except ValueError:
					continue
			if patternends:			
				#print patternends			
				x = max(patternends)
				#print x
			else: 
				print "#No anchor found in seq", head, pipes, gRNA
				continue
		if x < 25:
			print "#New alignment length is < 25", head, pipes, gRNA			
			continue
			
		else: 
			y = len(pipes)			
			last_pipe = x + 6
			#if last_pipe < y:
			#	print pipes, x, pipes[:last_pipe], "The next character was ", pipes[last_pipe]
			#else: 
			#	print pipes, "Complete"
			new_mRNA = mRNA[:last_pipe]
			new_pipes = pipes[:last_pipe]
			new_gRNA = gRNA[:last_pipe]
			z = len(new_pipes)
			new_PC = percent(new_pipes)
			if new_PC < 95:
				print "#PC too small", head, z, new_PC
				continue
			else: 
				#print new_mRNA, new_pipes, new_gRNA
				#replace mRNA, pipes, gRNA, C2 and PC in gff line, then print
				old_C2 = str(f[4])
				old_PC = str(f[5])				
				new_C2 = str(int(f[3]) + z)
				temp = line.replace(old_C2, new_C2, 1)
				line = temp.replace(old_PC, str(new_PC), 1)
				temp = line.replace(mRNA, new_mRNA)
				temp2 = temp.replace(pipes, new_pipes)
				line = temp2.replace(gRNA, new_gRNA) 
				print line,
