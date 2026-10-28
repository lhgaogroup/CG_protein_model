#!/bin/bash

export LD_LIBRARY_PATH=/usr/local/openmpi1.6.4/lib:/usr/local/lib:$LD_LIBRARY_PATH
export LC_NUMERIC=en_US.UTF-8
position='/usr/local/gromacs/bin'

ep=$(cat ../input_NC1_newC3_1-C3.dat | awk NR==1'{ print $1 }')
R0=$(cat ../input_NC1_newC3_1-C3.dat | awk NR==1'{ print $2 }')
al=$(cat ../input_NC1_newC3_1-C3.dat | awk NR==1'{ print $3 }')
be=$(cat ../input_NC1_newC3_1-C3.dat | awk NR==1'{ print $4 }')
tep=$(echo $ep | awk '{ printf "%.3f",$1*(1-gfep/2) }')
tR0=$(echo $R0 | awk '{ printf "%.3f",$1*(1-gfR0/2) }')
tal=$(echo $al | awk '{ printf "%.3f",$1*(1-gfal/2) }')
bem=$(echo $be | awk '{ printf "%.3f",$1*(1-gfbe/2) }')
bex=$(echo $be | awk '{ printf "%.3f",$1*(1+gfbe/2) }')

#这里的t**参数为1号物质的参数
for tbe in {$bem,$bex}
do
	cp -r start $tep-$tR0-$tal-$tbe; cd $tep-$tR0-$tal-$tbe; 
	chmod +x ./*;
	
	echo -e "$tep $tR0 $tal $tbe 1.0 1.35" |./TableM; mv table.xvg table_TB1_TB1.xvg
	ep2=$(echo $tep 1.163 | awk '{ printf "%.3f",sqrt($1*$2) }')
	R02=$(echo $tR0 0.525 | awk '{ printf "%.3f",($1+$2)/2 }')
	al2=$(echo $tal 11.442 | awk '{ printf "%.3f",sqrt($1*$2) }')
	be2=$(echo $tbe 11.907 | awk '{ printf "%.3f",sqrt($1*$2) }')
	echo -e "$ep2 $R02 $al2 $be2 1.0 1.35" |./TableM; mv table.xvg table_TB1_TB2.xvg
	
	echo "1: $tep $tR0 $tal $tbe" >> ./parameter_test.txt
	echo "2: $ep2 $R02 $al2 $be2" >> ./parameter_test.txt
	echo "3: 1.163 0.525 11.442 11.907" >> ./parameter_test.txt
	
	$position\/grompp_mpi -f em.mdp -c TBs_one.gro -p TBs_one.top -n TBs_one.ndx -o TBs_one_em
	$position\/grompp_mpi -f em.mdp -c TBs_400.gro -p TBs_400.top -n TBs_400.ndx -o TBs_400_em
	$position\/grompp_mpi -f em.mdp -c TBs_800.gro -p TBs_800.top -n TBs_800.ndx -o TBs_800_em
	/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_one_em -table table.xvg
	/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_400_em -table table.xvg
	/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun_mpi -v -deffnm TBs_800_em -table table.xvg
	$position\/grompp_mpi -f npt.mdp -c TBs_one_em.gro -p TBs_one.top -n TBs_one.ndx -o TBs_one_npt
	$position\/grompp_mpi -f npt.mdp -c TBs_400_em.gro -p TBs_400.top -n TBs_400.ndx -o TBs_400_npt
	$position\/grompp_mpi -f nvt.mdp -c TBs_800_em.gro -p TBs_800.top -n TBs_800.ndx -o TBs_800_nvt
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
	echo "NO.numb: $tep $tR0 $tal $tbe $sden 0.712 $errden $shan 31.149 $errhan $sten 22.890 $errten" >> ../../ag_NC1_newC3_1-C3.dat
	echo "$tep $tR0 $tal $tbe $sden 0.712 $errden $shan 31.149 $errhan $sten 22.890 $errten" >> ../ana_grids.dat
	echo "$tep $tR0 $tal $tbe $sden $shan $sten" >> ../LMIP_input.dat
	rm -r *{#,mdout*,em*,prev*}; cd ../
done

tim=0
while [ 1 ]
do
    if ls job* 1> /dev/null 2>&1; then
        sleep 1m
        tim=$[tim+1]
        if [ $tim -lt 300 ]; then
            echo "NO.numb: run_8-1.sh wait $tim minutes" >> ../wait_information.dat
        else
            exit
        fi
    else
        Lden=sl_d; Lhan=sl_h; Lten=sl_t
        chmod +x ./*;rm -r ../input_NC1_newC3_1-C3.dat
        sed -i '/0.00000/d' ./LMIP_input.dat
        sed -i '/2.477/d' ./LMIP_input.dat
        sed -i '/0.000/d' ./LMIP_input.dat
        sed -i '/nan/d' ./LMIP_input.dat
        if [ -s LMIP_input.dat ]; then
            while [ 1 ]
            do
                echo -e "4 3\n LMIP_input.dat\n LMIP_output.dat\n 1\n 0.712 31.149 22.890 $Lden $Lhan $Lten\n 10 10 10 10"|./LMIP
                sort -kROWX -n LMIP_output.dat > LMIP_sort.dat;echo $(cat ./LMIP_sort.dat | awk NR==1) >> ../AIM_collection.dat
                if [ -s LMIP_sort.dat ]; then
                    eps=$(head -1 LMIP_sort.dat | awk NR==1'{ print $1 }'); R0s=$(head -1 LMIP_sort.dat | awk NR==1'{ print $2 }')
                    als=$(head -1 LMIP_sort.dat | awk NR==1'{ print $3 }'); bes=$(head -1 LMIP_sort.dat | awk NR==1'{ print $4 }')
                    epm=$(tail -1 LMIP_sort.dat | awk NR==1'{ print $1 }'); R0m=$(tail -1 LMIP_sort.dat | awk NR==1'{ print $2 }')
                    alm=$(tail -1 LMIP_sort.dat | awk NR==1'{ print $3 }'); bem=$(tail -1 LMIP_sort.dat | awk NR==1'{ print $4 }')
                    Nep=$(echo $eps $epm | awk '{ printf "%.6f",$1*F_LP-$2*(F_LP-1) }')
                    NR0=$(echo $R0s $R0m | awk '{ printf "%.6f",$1*F_LP-$2*(F_LP-1) }')
                    Nal=$(echo $als $alm | awk '{ printf "%.6f",$1*F_LP-$2*(F_LP-1) }')
                    Nbe=$(echo $bes $bem | awk '{ printf "%.6f",$1*F_LP-$2*(F_LP-1) }')
                    echo $Nep $NR0 $Nal $Nbe $Lden $Lhan $Lten > ../input_NC1_newC3_1-C3.dat
                    echo $Nep $NR0 $Nal $Nbe "================NO.numb================" $Lden $Lhan $Lten >> ../AIM_collection.dat
                    break
                else
                    Lden=$(echo $Lden | awk '{ printf "%.6f",$1*F_DN }')
                    Lhan=$(echo $Lhan | awk '{ printf "%.6f",$1*F_HN }')
                    Lten=$(echo $Lten | awk '{ printf "%.6f",$1*F_TN }')
                fi
            done
        else
            exit
        fi
        break
    fi
done
