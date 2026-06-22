#!/bin/sh

#reads a multi-line fasta file from stdin and prints out a single line version 

#tr ' ' '_' |awk '/^>/&&NR>1{print "";}{ printf "%s",/^>/ ? $0" ":$0 }' | tr ' ' '\n' 

#also works, more understandable, doesn't leave trailing _'s. 

awk -v ORS= '/^>/ { $0 = (NR==1 ? "" : RS) $0 RS } END { printf RS }1' 




