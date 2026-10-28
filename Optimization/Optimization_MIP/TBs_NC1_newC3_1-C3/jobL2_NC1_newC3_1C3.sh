#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L2_NC1_newC3_1C3 
#$ -o L2_NC1_newC3_1C3.out.dat
#$ -e L2_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node10_ib
hostname
if [[ -e ~/bin/./run_start82 && ! -e ././run_start82 ]]; then cp ~/bin/./run_start82 . ; fi
chmod +x ././run_start82 ; time ././run_start82  
rm -f  jobL2_NC1_newC3_1C3.sh
