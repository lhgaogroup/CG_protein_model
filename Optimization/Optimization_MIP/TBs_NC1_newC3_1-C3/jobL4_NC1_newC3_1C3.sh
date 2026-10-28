#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L4_NC1_newC3_1C3 
#$ -o L4_NC1_newC3_1C3.out.dat
#$ -e L4_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node10_ib
hostname
if [[ -e ~/bin/./run_start84 && ! -e ././run_start84 ]]; then cp ~/bin/./run_start84 . ; fi
chmod +x ././run_start84 ; time ././run_start84  
rm -f  jobL4_NC1_newC3_1C3.sh
