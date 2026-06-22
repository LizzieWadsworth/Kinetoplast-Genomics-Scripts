#! /bin/sh

# script taken from home/sinclaircooper/shell_scripts on T7500 computer 
# sinclairs script to collapse a sequencing file
# run as follows: 
# cat file_to_collapse.fa | Collapser_single_step.sh > collapsed_filename

awk '{if(FNR%2==0){print $0}}' | sort | uniq -c | sort -k1,1nr | awk '{seqs++;if($1>1){print "SEQ_"$2"_x"$1;cseqs++;creads=creads+$1}else{print "SEQ_"$2"_x"$1 }}'|awk '{counter++;split($0,bits,"_|_x"); print ">@"counter"_"bits[3]"\n"bits[2]; }'
