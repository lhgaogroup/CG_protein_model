#!/bin/bash
chmod +x ./*.sh ;
source ../00_head.sh


ep_scaled_factor=temp_scaled

cp -r start file_tt_xtemp_scaled; cd file_tt_xtemp_scaled;

# The first parameter is SC-BB scaled factor, while the second parameter controls SC-WO scaled factor.
# SC-BB is currently being scanned.
echo -e "sequence_dipep\n temp_scaled\n temp_fixed\n " | $pospython/python3 ./main.py

bash ./make_tables.sh


$position\/grompp  -maxwarn 2 -f em.mdp -c CG_RES.gro -p topol.top -n index.ndx -o CG_RES_em

/usr/local/openmpi1.6.4/bin/mpirun -np 1 $position\/mdrun  -v -deffnm CG_RES_em -table table.xvg

$position\/grompp  -maxwarn 2 -f npt_dt10.mdp -c CG_RES_em.gro -p topol.top -n index.ndx -o CG_RES_npt_dt10

/usr/local/openmpi1.6.4/bin/mpirun -np 8 $position\/mdrun  -v -deffnm CG_RES_npt_dt10 -table table.xvg

echo -e "0\n" | $position\/trjconv -s CG_RES_npt_dt10.tpr -f CG_RES_npt_dt10.xtc -o CG_RES_noPBC.xtc -pbc mol -dt 10 -b 50000

$position\/trjconv -s CG_RES_npt_dt10.tpr -f CG_RES_npt_dt10.xtc -o CG_RES_cluster.gro -pbc cluster -n protein.ndx -dt 10 -b 50000



#统计rdf
#cp -r ./rdf_calculation/* ./

#重新打包tpr
#$position\/grompp  -maxwarn 2 -f npt_dt10.mdp -c CG_RES_npt_dt10.gro -p topol_for_rdf -n index.ndx -o CG_RES_for_rdf

#echo -e "0\n0\n1\n2\n3\n" | $position\/g_rdf -f CG_RES_noPBC -s CG_RES_for_rdf -n index_for_rdf.ndx -o rdf_CG -ng 4

#cp ./rdf_CG.xvg ./rdf_calculation/





#rtAC calculation
mv ./CG_RES_cluster.gro ./rtAC_calculation/
cd ./rtAC_calculation
ifort ./CG_rtAC_homo.f90 -o ./CG_rtAC_homo
chmod 777 ./*

sed -i "s/mass_SC/$mass_1/g" ./mass.dat
# The correctness of the mass matching can be verified using the rtAC_match.dat file.
echo -e "$n_frame $n_mol $n_bead\n $n_type\n CG_RES_cluster.gro rtAC.ndx mass.dat\n" | ./CG_rtAC_homo >> ./rtAC_match.dat



ifort ./Score.f90 -o Score
chmod 777 ./*


sed '1d' rtAC_distribution.dat >> ./rtAC_CG.xvg
sed '1d' $rtAC_AAmappingCG_filename >> ./rtAC_AA.xvg

for i in $( seq 1 1 $n_type )
	do
	y_colum=$(($i+1))
	echo -e "rtAC_AA rtAC_CG\n 1 $y_colum 1 $y_colum\n 100" | ./Score
	mv ./rtAC_AA-rtAC_CG.dat ./rtAC_AA-rtAC_CG_1-${y_colum}.dat
	arr[i]=$(tail -n 1 rtAC_AA-rtAC_CG_1-${y_colum}.dat | awk '{printf "%.3f",$3}')
	done

#summation
sum_arr=0
count_arr=${#arr[@]}
average_arr=0.0

for i in $( seq 1 1 $count_arr )
do
  sum_arr=$(echo $sum_arr ${arr[i]} | awk '{ printf "%.3f",$1+$2 }')
done
average_arr=$(echo $sum_arr $count_arr | awk '{ printf "%.3f",$1/$2 }')

# arr[1]–arr[i] hold the scores for each column; average_arr holds the average.

#Output
echo "$ep_scaled_factor   ${arr[*]}   $average_arr" >> ./rtAC_score_result.dat
echo "$ep_scaled_factor   ${arr[*]}   $average_arr" >> ../../rtAC_score_result_collection.dat

cd ../
rm -r *{#,mdout*,em*,prev*};
cd ../

