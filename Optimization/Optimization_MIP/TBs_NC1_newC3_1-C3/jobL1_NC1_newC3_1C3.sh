#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L1_NC1_newC3_1C3 
#$ -o L1_NC1_newC3_1C3.out.dat
#$ -e L1_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node10_ib
hostname
if [[ -e ~/bin/./run_start81 && ! -e ././run_start81 ]]; then cp ~/bin/./run_start81 . ; fi
chmod +x ././run_start81 ; time ././run_start81  
rm -f  jobL1_NC1_newC3_1C3.sh
