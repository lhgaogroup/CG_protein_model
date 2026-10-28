#!/bin/bash

# After the "=" sign, please enter the BAIM name and formula weight, respectively.
ab0=sidechain_LEU_nrexcl2_smallk_newNC_WO_details_1,****

sequence_dipep='L L'

# The distribution of ep to be scanned (this entry specifies the factor by which ep is multiplied; SC-NC/CO are multiplied by the same factor as well).
# Adjusted: currently scanning SC-BB. In order to scan SC-WO, the parameter order in 0_simulation.sh needs to be modified.
ep_scaled_start=0.900
ep_scaled_bin=0.020
ep_scaled_end=1.100

# Scaled factor SC-WO
ep_fixed=0.675


num=$(echo "scale=0;($ep_scaled_end-$ep_scaled_start)/(${ep_scaled_bin})+1" | bc)

# Number of parameters to be scaned
nn=11


if [ $num != $nn ];then
echo 'num is not equal to nn, please check!'
exit
fi



#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
nam=${ab0%%,*};ab1=${ab0#*,};mm1=${ab1%%,*};



rm -r op_dipep_rtac_$nam; cp -r op_dipep_rtac op_dipep_rtac_$nam; cd op_dipep_rtac_$nam/start


cd ..



n=0
for i in $( seq $ep_scaled_start $ep_scaled_bin $ep_scaled_end )
	do
		n=$((n+1))
		cp ./0_simulation.sh ./simulation_${n}.sh
		sed -i "s/temp_scaled/$i/g" ./simulation_$n.sh
		sed -i "s/temp_fixed/$ep_fixed/g" ./simulation_$n.sh
		sed -i "s/tt/$n/g" ./simulation_$n.sh
		sed -i "s/sequence_dipep/$sequence_dipep/g" ./simulation_$n.sh
	done

echo 'scale_factor   a[1-n]   average' >> ./rtAC_score_result_collection.dat


# Note that the count must match n.
xdpd_n_10_fix ./simulation_1.sh dipep_1 8 12
sleep 7s
xdpd_n_10_fix ./simulation_2.sh dipep_2 8 12
sleep 7s
xdpd_n_10_fix ./simulation_3.sh dipep_3 8 20
sleep 7s
xdpd_n_10_fix ./simulation_4.sh dipep_4 8 20
sleep 7s
xdpd_n_10_fix ./simulation_5.sh dipep_5 8 24
sleep 7s
xdpd_n_10_fix ./simulation_6.sh dipep_6 8 24
sleep 7s
xdpd_n_10_fix ./simulation_7.sh dipep_7 8 25
sleep 7s
xdpd_n_10_fix ./simulation_8.sh dipep_8 8 25
sleep 7s
xdpd_n_10_fix ./simulation_9.sh dipep_9 8 28
sleep 7s
xdpd_n_10_fix ./simulation_10.sh dipep_10 8 28
sleep 7s
xdpd_n_10_fix ./simulation_11.sh dipep_11 8 31
#sleep 7s
#xdpd_n_10_fix ./simulation_12.sh $nam\12 4 22
#sleep 7s
#xdpd_n_10_fix ./simulation_13.sh $nam\13 4 22
#sleep 7s
#xdpd_n_10_fix ./simulation_14.sh $nam\14 4 24
#sleep 7s
#xdpd_n_10_fix ./simulation_15.sh $nam\15 4 24



cp -r ../op_dipep_rtac.sh ./input_start.dat; cd ../
#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
