#!/bin/sh

# feed in the output from VCFtools, after filtering from freebayes
#Output in the format
# mO Position:Reference->Alternate Depth Reference_count:Alternative_count Reference/depth Alternative/depth


grep -v '#' $1 | sed 's/:/ /g' | awk '{ propR = $18 / $17 ; propA = $20 / $17 ; printf "%s %i:%s->%s DP:%i %i:%i %0.2f %0.2f \n", $1, $2, $4, $5, $17, $18, $20, propR, propA}' > $2


