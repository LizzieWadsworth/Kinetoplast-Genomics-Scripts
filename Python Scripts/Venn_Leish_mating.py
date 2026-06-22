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

P1 = set() #Parent 1 = L747
P2 = set() #Parent 2 = MA37

H1 = set() # Hybrid LMA-IIIA
H2 = set() # Hybrid LMA-H9
H3 = set() # Hybrid LMA-O4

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

fill_list('L747', P1)
fill_list('MA37', P2)
fill_list('LMA-IIIA', H1)
fill_list('LMA-H9', H2)
fill_list('LMA-O4', H3)

cP1 = 'yellow' # colour parent L747
cP2 = 'cyan' # colour parent MA37
cC1 = 'limegreen' # colour hybrids

ap = 0.9 #alpha value for all venns

# First Venn - 2 parents 
v = venn2(([P1, P2]), ('L747', 'MA37'), set_colors=(cP1, cP2))
resize(v)
plt.savefig('Parents.png', bbox_inches='tight')
plt.close()

# LMA-IIIA
v = venn3(([P1, P2, H1]), ('L747', 'MA37', 'LMA-IIIA'), set_colors=(cP1, cP2, cC1), alpha=ap)
resize(v)
plt.savefig('LMA-IIIA_vPs', bbox_inches='tight')
plt.close()
# LMA-H9
v = venn3(([P1, P2, H2]), ('L747', 'MA37', 'LMA-H9'), set_colors=(cP1, cP2, cC1), alpha=ap)
resize(v)
plt.savefig('LMA-H9_vPs', bbox_inches='tight')
plt.close()
# LMA-O4
v = venn3(([P1, P2, H3]), ('L747', 'MA37', 'LMA-O4'), set_colors=(cP1, cP2, cC1), alpha=ap)
resize(v)
#v.get_label_by_id("001").set_y(-0.35)
plt.savefig('LMA-O4_vPs', bbox_inches='tight')
plt.close()

# All 386 Hybrids
LMAs = H1|H2|H3
v = venn3(([P1, P2, LMAs]), ('L747', 'MA37', 'Hybrids'), set_colors=(cP1, cP2, cC1), alpha=ap)
resize(v)
plt.savefig('All_Hybrids_vPs', bbox_inches='tight')
plt.close()

# Compare hybrids 
v = venn3(([H1, H2, H3]), ('LMA-IIIA', 'LMA-H9', 'LMA-O4'), set_colors=('green', 'blue', 'purple'), alpha=ap)
resize(v)
plt.savefig('LMA-Hybrids', bbox_inches='tight')
plt.close()


