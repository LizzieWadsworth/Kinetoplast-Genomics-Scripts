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

P1_PF = set() #Parent 1 = 247
P1_BF = set() #Parent 1 BSF
P2_PF = set() #Parent 2 = 927
P3_PF = set() #Parent 3 = 386 
P3_BF = set() #Parent 3 BSF

H1 = set() # Hybrid 196, BSF 247 x 386
H2 = set() # Hybrid 34, BSF 247 x 386
H3 = set() # Hybrid 384, PCF 247 x 386
H4 = set() # Hybrid 387, PCF 247 x 386 
H5 = set() # Hybrid 71, PCF 247 x 927
H6 = set() # Hybrid 87, PCF 247 x 927
H7 = set() # Hybrid 89, BSF 247 x 927
H8 = set() # Hybrid 92, BSF 247 x 927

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

fill_list('PCF_247_Parent', P1_PF)
fill_list('BSF_247_Parent', P1_BF)
fill_list('PCF_927_Parent', P2_PF)
fill_list('PCF_386_Parent', P3_PF)
fill_list('BSF_386_Parent', P3_BF)
fill_list('BSF_H196', H1)
fill_list('BSF_H34', H2)
fill_list('PCF_H384', H3)
fill_list('PCF_H387', H4)
fill_list('PCF_H71', H5)
fill_list('PCF_H87', H6)
fill_list('BSF_H89', H7)
fill_list('BSF_H92', H8)

cP1 = 'yellow' # colour parent 247
cP2 = 'magenta'# colour parent 927
cP3 = 'cyan' # colour parent 386
cC1 = 'limegreen' # colour cross1 247x386 hybrids
cC2 = 'salmon' # colour cross2 247x927 hybrids

ap = 0.9 #alpha value for all venns

# First Venn - 3 parents
P1 = P1_PF|P1_BF
P3 = P3_PF|P3_BF

# First Venn - 3 parents named Tbg386...
v = venn3(([P1, P2_PF, P3]), ('Tbb247', 'Tbb927', 'Tbg386'), set_colors=(cP1, cP2, cP3), alpha=ap)
resize(v)
t = "Three parents are evolutionarily distinct"
plt.title(t, fontsize=18)
plt.savefig('PF_parents_BSP.png', bbox_inches='tight', alpha=ap)
plt.close()

# 386 Parent BSF vs. PCF
v = venn2_unweighted(([P3_BF, P3_PF]), ('Parent 386 BSF', 'Parent 386 PCF'), set_colors=('red', 'yellow'))
resize(v)
plt.savefig('Parent_386_PF_v_BF', bbox_inches='tight')
plt.close()

# 247 Parent BSF vs. PCF
v = venn2(([P1_BF, P1_PF]), ('Parent 247 BSF', 'Parent 247 PCF'), set_colors=('red', 'yellow'))
resize(v)
plt.savefig('Parent_247_PF_v_BF', bbox_inches='tight')
plt.close()

# 386 Hybrid 1
v = venn3(([P1, P3, H1]), ('Parent 247', 'Parent 386', 'Hybrid 196'), set_colors=(cP1, cP3, cC1), alpha=ap)
resize(v)
plt.savefig('H196_vPs', bbox_inches='tight')
plt.close()
# 386 Hybrid 2
v = venn3(([P1, P3, H2]), ('Parent 247', 'Parent 386', 'Hybrid 34'), set_colors=(cP1, cP3, cC1), alpha=ap)
resize(v)
plt.savefig('H34_vPs', bbox_inches='tight')
plt.close()
# 386 Hybrid 3
v = venn3(([P1, P3, H3]), ('Parent 247', 'Parent 386', 'Hybrid 384'), set_colors=(cP1, cP3, cC1), alpha=ap)
resize(v)
# move label C only label up (001)
v.get_label_by_id("001").set_y(-0.35)
plt.savefig('H384_vPs', bbox_inches='tight')
plt.close()
# 386 Hybrid 4
v = venn3(([P1, P3, H4]), ('Parent 247', 'Parent 386', 'Hybrid 387'), set_colors=(cP1, cP3, cC1), alpha=ap)
# move label C only label down (001)
v.get_label_by_id("001").set_y(-0.4)
resize(v)
plt.savefig('H387_vPs', bbox_inches='tight')
plt.close()
# All 386 Hybrids
H386 = H1|H2|H3|H4
v = venn3(([P1, P3, H386]), ('Tbb247', 'Tbg386', 'Hybrids'), set_colors=(cP1, cP3, cC1), alpha=ap)
resize(v)
plt.savefig('384Hybrids_vPs', bbox_inches='tight')
plt.close()
# 386 Hybrids vs Parent 247 and Parent 927 
v = venn3(([P1, P2_PF, H386]), ('Parent 247', 'Parent 927', '247x386 Hybrids'), set_colors=(cP1, cP2, cC1), alpha=ap)
resize(v)
v.get_label_by_id("A").set_x(0.02)
v.get_label_by_id("A").set_y(0.3)
plt.savefig('384Hybrids_vP247_P927s', bbox_inches='tight')
plt.close()
# 386 Hybrids vs Parent 386 and Parent 927 
v = venn3(([P3, P2_PF, H386]), ('Parent 386', 'Parent 927', '247x386 Hybrids'), set_colors=(cP3, cP2, cC1), alpha=ap)
resize(v)
#v.get_label_by_id("111").set_y(0.05)
#v.get_label_by_id("011").set_y(-0.05)
v.get_label_by_id("A").set_x(0.02)
v.get_label_by_id("A").set_y(0.35)
plt.savefig('384Hybrids_vP386_P927s', bbox_inches='tight')
plt.close()
# 927 Hybrid 1
v = venn3(([P1, P2_PF, H5]), ('Parent 247', 'Parent 927', 'Hybrid 71'), set_colors=(cP1, cP2, cC2), alpha=ap)
resize(v)
plt.savefig('H71_vPs', bbox_inches='tight')
plt.close()
# 927 Hybrid 2
v = venn3(([P1, P2_PF, H6]), ('Parent 247', 'Parent 927', 'Hybrid 87'), set_colors=(cP1, cP2, cC2), alpha=ap)
resize(v)
plt.savefig('H87_vPs', bbox_inches='tight')
plt.close()
# 927 Hybrid 3
v = venn3(([P1, P2_PF, H7]), ('Parent 247', 'Parent 927', 'Hybrid 71'), set_colors=(cP1, cP2, cC2), alpha=ap)
resize(v)
plt.savefig('H89_vPs', bbox_inches='tight')
plt.close()
# 927 Hybrid 4
v = venn3(([P1, P2_PF, H8]), ('Parent 247', 'Parent 927', 'Hybrid 87'), set_colors=(cP1, cP2, cC2), alpha=ap)
resize(v)
plt.savefig('H92_vPs', bbox_inches='tight')
plt.close()
# All 927 Hybrids
H927 = H5|H6|H7|H8
v = venn3(([P1, P2_PF, H927]), ('Tbb247', 'Tbb927', 'Hybrids'), set_colors=(cP1, cP2, cC2), alpha=ap)
resize(v)
plt.savefig('927Hybrids_vPs', bbox_inches='tight')
plt.close()
# 927 Hybrids vs Parent 386 and Parent 927 
v = venn3(([P3, P2_PF, H927]), ('Tbg386', 'Tbb927', '247x927 Hybrids'), set_colors=(cP3, cP2, cC2), alpha=ap)
resize(v)
v.get_label_by_id("100").set_x(-0.6)
plt.savefig('927Hybrids_vP386_P927s', bbox_inches='tight')
plt.close()

# 927 Hybrids vs 386 Hybrids
v = venn2(([H386, H927]), ('247x386 Hybrids', '247x927 Hybrids'), set_colors=(cC1, cC2), alpha=ap)
resize(v)
plt.savefig('927_v_386_Hybrids', bbox_inches='tight')
plt.close()
# 927 Hybrids vs 386 Hybrids vs 247 Parent
v = venn3(([H386, H927, P1]), ('247x386 Hybrids', '247x927 Hybrids', 'Parent 247'), set_colors=(cC1, cC2, cP1), alpha=ap)
resize(v)
plt.savefig('927_v_386_Hybrids_vP247', bbox_inches='tight')
plt.close()
# 927 Hybrids vs 386 Hybrids vs 386 Parent
v = venn3(([H386, H927, P3]), ('247x386 Hybrids', '247x927 Hybrids', 'Parent 386'), set_colors=(cC1, cC2, cP3), alpha=ap)
resize(v)
plt.savefig('927_v_386_Hybrids_vP386', bbox_inches='tight')
plt.close()
# 927 Hybrids vs 386 Hybrids vs 927 Parent
v = venn3(([H386, H927, P2_PF]), ('247x386 Hybrids', '247x927 Hybrids', 'Parent 927'), set_colors=(cC1, cC2, cP2), alpha=ap)
resize(v)
plt.savefig('927_v_386_Hybrids_vP927', bbox_inches='tight')
plt.close()



# 4 item Venns, for comparing all 4 hybrids
cmap = ['darkgreen', 'forestgreen', 'limegreen', 'lawngreen']
Hs386 = {}
Hs386['PCF_H384'] = H3
Hs386['PCF_H387'] = H4
Hs386['BSF_H34'] = H2
Hs386['BSF_H196'] = H1
cols=['2', '2', '2', '2']
venn(Hs386, cmap=cmap)
plt.savefig('4_386_Hs.png', bbox_inches='tight')
plt.close()

# 4 item Venns, for comparing all 4 hybrids
cmap = ['salmon', 'tomato', 'coral', 'chocolate']
Hs927 = {}
Hs927['PCF_H89'] = H7
Hs927['PCF_H92'] = H8
Hs927['BSF_H71'] = H5
Hs927['BSF_H87'] = H6
cols=['2', '2', '2', '2']
venn(Hs927, cmap=cmap)
plt.savefig('4_927_Hs.png', bbox_inches='tight')
plt.close()

# Compare 386 Hybrids, 927 Hybrids, 3 x Parents (5 Venns) 
cmap = ['yellow', 'magenta', 'cyan', 'limegreen', 'salmon']
All = {}
All['Parent 247']= P1
All['Parent 927']= P2_PF
All['Parent 386']= P3
All['247x386 Hybrids']= H386
All['247x927 Hybrids']= H927
petals = generate_petal_labels(All.values(), fmt="{size}")
print(petals)
to_del = []
for pet, num in petals.items():
	if int(num) == 0:
		to_del.append(pet)
for item in to_del:
	del petals[item]
print(petals)
draw_venn(petal_labels=petals, dataset_labels=All.keys(), hint_hidden=False, colors=generate_colors(n_colors=5), figsize=(8, 8), fontsize=14, legend_loc="best", ax=None)
plt.savefig('4_All.png', bbox_inches='tight')
plt.close()



