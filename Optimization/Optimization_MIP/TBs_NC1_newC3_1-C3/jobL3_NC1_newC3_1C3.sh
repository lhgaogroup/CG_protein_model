#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L3_NC1_newC3_1C3 
#$ -o L3_NC1_newC3_1C3.out.dat
#$ -e L3_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node10_ib
hostname
if [[ -e ~/bin/./run_start83 && ! -e ././run_start83 ]]; then cp ~/bin/./run_start83 . ; fi
chmod +x ././run_start83 ; time ././run_start83  
rm -f  jobL3_NC1_newC3_1C3.sh
