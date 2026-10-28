#!/bin/bash


workstation=3
if [ $workstation == 1 ] ;then # 7-13
export LD_LIBRARY_PATH=/usr/local/openmpi2.1.1.i17/lib:/usr/local/lib:$LD_LIBRARY_PATH
export LC_NUMERIC=en_US.UTF-8
position='/usr/local/gromacs4.6.5/bin/'
libposition='/usr/local/openmpi2.1.1.i17/bin/'
pospython="/usr/bin/"

elif [ $workstation == 2 ] ;then #11-5
export LD_LIBRARY_PATH=/usr/local/openmpi1.6.4/lib:/usr/local/lib:$LD_LIBRARY_PATH
export LC_NUMERIC=en_US.UTF-8
position='/usr/local/gromacs/bin'
libposition='/usr/local/openmpi1.6.4/bin/'
pospython="/backup/home/maming/Python/Python3.6.8/bin"

else #10
export LD_LIBRARY_PATH=/usr/local/openmpi1.6.4/lib:/usr/local/lib:$LD_LIBRARY_PATH
export LC_NUMERIC=en_US.UTF-8
position='/usr/local/gromacs4.5.5.icc/bin'
libposition='/usr/local/openmpi1.6.4/bin'
source	$position/GMXRC.bash
pospython="/backup/home/maming/Python/Python3.6.8/bin"
fi 

# The control of the analyzing rtAC.
n_frame=15000
n_mol=8
n_bead=8

n_type=4

mass_1=57.115


rtAC_AAmappingCG_filename='rtAC_distribution_LL.dat'
