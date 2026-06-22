#!/usr/bin/python

import sys 

uned_file = sys.argv[1]

ed_file = sys.argv[2]

uned = ''
ed = ''
ts = ''

with open(uned_file, 'r') as f:
	for line in f:
		if '>' in line:
			continue
		else:
			uned = line.strip() 

f.close() 

with open(ed_file, 'r') as f: 
        for line in f:
                if '>' in line:
                        print line.strip()
                else:
                        ed = line.strip() 

u = 0 
e = 0 

while u < len(uned):
	if uned[u] == ed[e]:
		ts += uned[u]
		u +=1
		e +=1 
	elif uned[u] == 'T':
		u +=1
	elif ed[e] == 'T':
		ts += 't'
		e+=1
	else:
		print "Uned u and e dont match ", uned[u], " ", ed[e], " ", u, " ", e
		sys.exit()


#print "Uned == "
#print uned
#print "Ed == "
#print ed
#print "Ts =="
print ts
