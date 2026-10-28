#!/bin/bash

export LD_LIBRARY_PATH=/usr/local/openmpi1.6.4/lib:/usr/local/lib:$LD_LIBRARY_PATH
export LC_NUMERIC=en_US.UTF-8
position='/usr/local/gromacs/bin'

echo "Number epsilon R0 al be Den-sim Den-ref Den-err dH-sim dH-ref dH-err Ten-sim Ten-ref Ten-err" >> ../a100ns_NC1_newC3_1-C3.dat
rden=0.712
rhan=31.149
rten=22.890
for tt in $(seq 1 1 2)
do
tep=$(cat ./t100ns_NC1_newC3_1-C3.dat | awk NR==$tt'{ print $1 }')
tR0=$(cat ./t100ns_NC1_newC3_1-C3.dat | awk NR==$tt'{ print $2 }')
tal=$(cat ./t100ns_NC1_newC3_1-C3.dat | awk NR==$tt'{ print $3 }')
tbe=$(cat ./t100ns_NC1_newC3_1-C3.dat | awk NR==$tt'{ print $4 }')

cp -r start test_100ns$tt; cd test_100ns$tt;
chmod +x ./*; echo -e "$tep $tR0 $tal $tbe 1.0" |./table; mv table.xvg table_TB1_TB2.xvg
$position\/grompp_mpi -f em.mdp -c TBs_one.gro -p TBs_one.top -n TBs_one.ndx -o TBs_one_em
$position\/grompp_mpi -f em.mdp -c TBs_400.gro -p TBs_400.top -n TBs_400.ndx -o TBs_400_em
$position\/grompp_mpi -f em.mdp -c TBs_800.gro -p TBs_800.top -n TBs_800.ndx -o TBs_800_em
/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_one_em -table table.xvg
/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_400_em -table table.xvg
/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_800_em -table table.xvg
$position\/grompp_mpi -f 100ns_npt.mdp -c TBs_one_em.gro -p TBs_one.top -n TBs_one.ndx -o TBs_one_npt
$position\/grompp_mpi -f 100ns_npt.mdp -c TBs_400_em.gro -p TBs_400.top -n TBs_400.ndx -o TBs_400_npt
$position\/grompp_mpi -f 100ns_nvt.mdp -c TBs_800_em.gro -p TBs_800.top -n TBs_800.ndx -o TBs_800_nvt
/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_one_npt -table table.xvg
/usr/local/openmpi1.6.4/bin/mpirun -np 4 $position\/mdrun_mpi -v -deffnm TBs_400_npt -table table.xvg
/usr/local/openmpi1.6.4/bin/mpirun -np 4 $position\/mdrun_mpi -v -deffnm TBs_800_nvt -table table.xvg
echo -e "4   \n"| $position\/g_energy_mpi -f TBs_one_npt -b 2000  > ss_TBs_one_npt.dat
echo -e "4 13\n"| $position\/g_energy_mpi -f TBs_400_npt -b 2000  > ss_TBs_400_npt.dat
echo -e "27  \n"| $position\/g_energy_mpi -f TBs_800_nvt -b 20000 > ss_TBs_800_nvt.dat
var1=$(cat ss_TBs_one_npt.dat | awk NR==7'{ print $2 }')
var2=$(cat ss_TBs_400_npt.dat | awk NR==7'{ print $2 }'); shan=$(echo $var2 $var1 | awk '{ printf "%.3f",2.477-($1/400-$2) }')
var3=$(cat ss_TBs_400_npt.dat | awk NR==8'{ print $2 }'); sden=$(echo $var3 | awk '{ printf "%.5f",$1/1000 }')
var4=$(cat ss_TBs_800_nvt.dat | awk NR==7'{ print $2 }'); sten=$(echo $var4 | awk '{ printf "%.3f",$1/20   }')
errden=$(echo $sden | awk '{ printf "%.5f",($1-0.712)/0.712 }')
errhan=$(echo $shan | awk '{ printf "%.5f",($1-31.149)/31.149 }')
errten=$(echo $sten | awk '{ printf "%.5f",($1-22.890)/22.890 }')
echo "$tt $tep $tR0 $tal $tbe $sden $rden $errden $shan $rhan $errhan $sten $rten $errten" >> ../a100ns_NC1_newC3_1-C3.dat
rm -r *{#,mdout*,em*,prev*}; cd ../
done
