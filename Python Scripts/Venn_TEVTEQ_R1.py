#!/usr/bin/python3

# Uses pyvenn https://pypi.org/project/venn/ for 4-item Venns 
# Uses matplotlib-venn https://pypi.org/project/matplotlib-venn/ for 2 and 3-item Venns (more customisable)

import sys
import matplotlib.pyplot as plt
from venn import venn
from venn import pseudovenn
from venn import generate_petal_labels, draw_venn, generate_colors
from matplotlib_venn import venn2, venn3, venn2_unweighted, venn3_unweighted, venn3_circles



# Write out which Venns you want 
# Make colour for each Sample 
# Can run this whenever/ if ever update the minicircles so get all Venns at once

Bot = set() #Botat1.1
Rot = set() #Rotat1.2
Dod = set() #Dodola943
MU10 = set() #MU10
OVI = set() # OVI
SB5 = set() # STIB805
TeAP = set() # TeAP

def fill_list(base, bset):
	hfile = base + '.minicircles.dbmatched.hdr'
	with open(hfile, 'r') as f:
		for line in f:
			bset.add(line.strip())
def resize(vennd):
	for t in vennd.set_labels: t.set_fontsize(16)
	ids = ["001", "101", "100", "110", "111", "011", "010"] 
	for item in ids:
		try:	
			vennd.get_label_by_id(item).set_fontsize(14)
		except: # Either AttributeError (no overlap) or IndexError (2-venn doesn't have loc)
			continue

fill_list('Botat', Bot)
fill_list('Rotat1.2', Rot)
fill_list('STIB805', SB5)
fill_list('Dodola943', Dod)
fill_list('MU10', MU10)
fill_list('TeAP', TeAP)
fill_list('OVI', OVI)

cB = 'yellow' # colour Botat
cR = 'magenta'# colour Rotat
cS = 'cyan' # colour STIB805
cD = 'limegreen' # Dodola943
cM = 'salmon' # Mu10
cT = 'purple' # TeAP
cO = 'red' # OVI

ap = 0.9 #alpha value for all venns

# First Venn - OVI, TeAP, Dod
v = venn3(([OVI, TeAP, Dod]), ('OVI', 'TeAP', 'Dodola943'), set_colors=(cO, cT, cD), alpha=ap)
resize(v)
#t = "Three parents are evolutionarily distinct"
#plt.title(t, fontsize=18)
plt.savefig('OVI_TeAP_Dodola.png', bbox_inches='tight', alpha=ap)
plt.close()

#Compare 2 sets
S1 = OVI|TeAP|Dod
S2 = Rot|Bot|SB5|MU10

# 927 Hybrids vs 386 Hybrids
v = venn2(([S1, S2]), ('Set1', 'Set2'), set_colors=(cO, cR), alpha=ap)
resize(v)
plt.savefig('Set1v2', bbox_inches='tight')
plt.close()

# 4 item Venns, for comparing all 4 hybrids
cmap = ['darkgreen', 'forestgreen', 'limegreen', 'lawngreen']
Hs386 = {}
Hs386['MU10'] = MU10
Hs386['STIB805'] = SB5
Hs386['Botat1.1'] = Bot
Hs386['Rotat1.2'] = Rot
cols=['2', '2', '2', '2']
venn(Hs386, cmap=cmap)
plt.savefig('Single_minis.png', bbox_inches='tight')
plt.close()



