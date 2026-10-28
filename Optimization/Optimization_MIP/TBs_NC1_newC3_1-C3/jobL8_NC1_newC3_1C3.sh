#!/bin/sh
#$ -pe thread 4
#$ -S /bin/sh
#$ -N L8_NC1_newC3_1C3 
#$ -o L8_NC1_newC3_1C3.out.dat
#$ -e L8_NC1_newC3_1C3.out.dat
#$ -cwd
#$ -q parallel.q@node11_ib
hostname
if [[ -e ~/bin/./run_start88 && ! -e ././run_start88 ]]; then cp ~/bin/./run_start88 . ; fi
chmod +x ././run_start88 ; time ././run_start88  
rm -f  jobL8_NC1_newC3_1C3.sh
