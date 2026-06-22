#! /bin/sh

#Run as follows:
# Cat file.gff | gff_to_uncollapsed_read_number.ss
# OR
# Cat file.out | gff_to_uncollapsed_read_number.ss
# As can use output from filter_edited.py directly 


egrep -v '#|\$' | sed 's/=/ /g' | sed 's/;/ /g' | awk '{print $10}' | sed 's/_/ /g' | awk '{print $3}' | uniq -c | Numbs.py 

