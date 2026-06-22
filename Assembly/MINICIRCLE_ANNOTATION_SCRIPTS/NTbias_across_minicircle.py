#! /usr/bin/python3 

import sys
import pickle
import numpy as np
import itertools as it
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Alphabet import generic_dna

minifile = sys.argv[1]

def get_score(seq, biases):
    return sum([biases[pos][base] for (pos, base) in enumerate(seq)])/float(len(seq))

# First read in the nt biases of gRNAs found by alignment to edited mRNA
# This is the proportion of each base along at each position of the gRNAs.
# gRNAs have been aligned separately at their 5' ends and at their 3' ends
# The biases start 80nt upstream from either the 5' or 3' end and are 160nt long
with open('/home/lizzie/Documents/ASSEMBLYS/MINICIRCLE_ANNOTATION_SCRIPTS/gRNA_nt_biases.txt', 'rb') as o:
    biases = pickle.load(o)

# the length of the biases (160nt)
length = len(biases['5'])

# upstream offset
offset = 80

# plot of nucleotide biases
lc = it.cycle(('C0', 'C1'))
fig, axes = plt.subplots(2, 4, sharex='all', sharey='all', figsize=(16, 10))
plt.subplots_adjust(left=0.04, right=0.99, wspace=0.1)
plt.suptitle("Nucleotide biases of gRNAs aligned at their 5' and 3' ends")
for col, base in enumerate('ACGT'):
    for row, align_end in enumerate(['5', '3']):
        axes[row, col].plot(np.arange(length)-offset, [biases[align_end][pos][base] for pos in range(length)], marker='.', color=next(lc))

        axes[row, col].set_title(base)
        axes[row, col].set_xlabel("Position relative to {}' end".format(align_end))
        axes[row, col].set_ylabel('Relative frequency')
        axes[row, col].xaxis.grid(color='LightGrey', linestyle='-')
        axes[row, col].set_axisbelow(True)
        axes[row, col].axhline(0, ls='--')
        axes[row, col].axvline(0, ls='--')


# Read in the sequences to score using the nt biases. 
# I'm using minicircle sequences here, Lizzie, you'll need to read in your read sequences instead.
minicircles = SeqIO.to_dict(SeqIO.parse(minifile, 'fasta', generic_dna))

# just scoring one minicircle here as an example but would do all minicircles normally
for mO_record in list(minicircles.values()):
    fig, axes = plt.subplots(1, 1) #new subplot for every minicircle
    # extract the sequence of the minicircle
    seq = mO_record.seq.upper()
    name = mO_record.id

    # x-axis positions start from offset
    x = range(offset, offset+len(seq)-length)

    # for each position along a sequence calculate 3' and 5' scores 
    # based on nt bias to obtain vectors of scores
    for align_end in ['5', '3']:
        score_vector = [get_score(seq[i:i+length], biases[align_end]) for i in range(len(seq)-length)]

        axes.plot(x, score_vector, label="{}'".format(align_end))

    axes.set_title("Minicircle {}\nBlue peaks correspond to the 5' ends of gRNAs\n" 
                    "Orange peaks correspond to the 3' ends of gRNAs".format(name))
    axes.set_xlabel('distance along minicircle')
    axes.set_ylabel('score')
    axes.legend()
    png_file = name + "_bias.png"
    plt.savefig(png_file)
    plt.close() # closes each plot after use
print("Bias graphs savesd as .png files")
