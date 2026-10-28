#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L6_NC1_newC3_1C3 
#$ -o L6_NC1_newC3_1C3.out.dat
#$ -e L6_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node11_ib
hostname
if [[ -e ~/bin/./run_start86 && ! -e ././run_start86 ]]; then cp ~/bin/./run_start86 . ; fi
chmod +x ././run_start86 ; time ././run_start86  
rm -f  jobL6_NC1_newC3_1C3.sh
