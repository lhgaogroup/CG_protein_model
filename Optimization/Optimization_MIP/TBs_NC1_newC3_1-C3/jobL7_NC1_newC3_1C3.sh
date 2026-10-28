#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L7_NC1_newC3_1C3 
#$ -o L7_NC1_newC3_1C3.out.dat
#$ -e L7_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node11_ib
hostname
if [[ -e ~/bin/./run_start87 && ! -e ././run_start87 ]]; then cp ~/bin/./run_start87 . ; fi
chmod +x ././run_start87 ; time ././run_start87  
rm -f  jobL7_NC1_newC3_1C3.sh
