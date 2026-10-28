#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L5_NC1_newC3_1C3 
#$ -o L5_NC1_newC3_1C3.out.dat
#$ -e L5_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node11_ib
hostname
if [[ -e ~/bin/./run_start85 && ! -e ././run_start85 ]]; then cp ~/bin/./run_start85 . ; fi
chmod +x ././run_start85 ; time ././run_start85  
rm -f  jobL5_NC1_newC3_1C3.sh
