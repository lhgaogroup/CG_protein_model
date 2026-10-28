#!/bin/bash
## This script, together with the TBs_start file (including all of its contents),
# applies the meta-MIP method to optimize the ¦Å, R0, ¦Á, and ¦Â
# parameters for the BAIM self interaction, for the given bonding parameters
# (L0, Kb), in order to match three properties: density, enthalpy, and surface
# tension.






# After the "=" sign, please enter, in order, the BAIM name, formula weight, and the parameters ¦Å, R0, ¦Á, and ¦Â 
# (keep parameters to 3 decimal places, separated by the English character ",", the same below)
ab0=NC1_newC3_1,30.050,1.319,0.447,12.784,14.790


# After the "=" sign, please enter, in order, six interaction parameters
# between BAIM and Cn -- L0, kb, ¦Å(/2.477), R0, ¦Á, and ¦Â -- followed by the
# three property parameters of the combined molecule: density, enthalpy, and
# surface tension, for a total of 9 parameters.
ac0=0.314,5000,0,0,0,0,0.712,31.149,22.890


# After the "=" sign, please enter, in order: the interval factors for the
# parameters to be optimized (¦Å, R0, ¦Á, and ¦Â), the LMIP reference columns,
# and the scaling factors.
ad0=0.01,0.015,0.02,0.02,11,1.3


# After the "=" sign, please enter, in order, the initial error limits and their
# loosening multipliers for the fitted properties: density, enthalpy, and
# surface tension.
ae0=0.050,0.050,0.050,1.1,1.2,1.2


# After the "=" sign, please enter the Cn bead number: 1 for C2, 2 for C3, 3 for C4.
chs=2


# After the "=" sign, enter the number of scripts to call: 1 for 1 script, 2 for 4 scripts, 3 for 8 scripts.
nds=3


#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
nam=${ab0%%,*};ab1=${ab0#*,};mm1=${ab1%%,*};ab2=${ab1#*,};tep=${ab2%%,*};ab3=${ab2#*,};tR0=${ab3%%,*};ab4=${ab3#*,}
tal=${ab4%%,*};tbe=${ab4#*,};

tL0=${ac0%%,*};ac1=${ac0#*,};tkb=${ac1%%,*};ac2=${ac1#*,};ep2=${ac2%%,*};ac3=${ac2#*,};R02=${ac3%%,*};ac4=${ac3#*,}
al2=${ac4%%,*};ac5=${ac4#*,};be2=${ac5%%,*};ac6=${ac5#*,};den=${ac6%%,*};ac7=${ac6#*,};han=${ac7%%,*};ten=${ac7#*,}

fep=${ad0%%,*};ad1=${ad0#*,};fR0=${ad1%%,*};ad2=${ad1#*,};fal=${ad2%%,*};ad3=${ad2#*,};fbe=${ad3%%,*};ad4=${ad3#*,}
row=${ad4%%,*};flp=${ad4#*,}

ldn=${ae0%%,*};ae1=${ae0#*,};lhn=${ae1%%,*};ae2=${ae1#*,};ltn=${ae2%%,*};ae3=${ae2#*,};fdn=${ae3%%,*};ae4=${ae3#*,}
fhn=${ae4%%,*};ftn=${ae4#*,}


if   [ $chs -eq 1 ]; then
    na3=C2;mm3=30.07;L03=0.37;kk3=1250;ep3=0.867;R03=0.478;al3=9.846;be3=10.999
elif [ $chs -eq 2 ]; then
    na3=C3;mm3=43.089;L03=0.41;kk3=1250;ep3=1.163;R03=0.525;al3=11.442;be3=11.907
elif [ $chs -eq 3 ]; then
    na3=C4;mm3=58.12;L03=0.45;kk3=1250;ep3=1.759;R03=0.578;al3=12.798;be3=14.254
else
    echo "wrong of Cn-choose"\!
    exit
fi

rm -r TBs_$nam-$na3; cp -r TBs_start TBs_$nam-$na3; cd TBs_$nam-$na3/start/start
sed -i "s/mmm1/$mm1/g" ./MCGMD.itp; sed -i "s/mmm2/$mm3/g" ./MCGMD.itp;
sed -i "s/rrrr/$tL0/g" ./MCGMD.itp;sed -i "s/kbkb/$tkb/g" ./MCGMD.itp;chmod +x ./*
echo -e "$ep3 $R03 $al3 $be3 1.0 1.35" |./TableM; mv table.xvg table_TB2_TB2.xvg

cd ../;sed -i "s/name/$nam-$na3/g" ./*.sh; sed -i "s/denc/$den/g" ./*.sh
sed -i "s/hanc/$han/g" ./*.sh; sed -i "s/tenc/$ten/g" ./*.sh
sed -i "s/ep3/$ep3/g" ./*.sh
sed -i "s/R03/$R03/g" ./*.sh
sed -i "s/al3/$al3/g" ./*.sh
sed -i "s/be3/$be3/g" ./*.sh

cd ../; chmod +x ./*; sed -i "s/ttt1/$ab0/g" ./run*
sed -i "s/ttt2/$ac0/g" ./run*; sed -i "s/ttt3/$ad0/g" ./run*
sed -i "s/ttt4/$ae0/g" ./run*; sed -i "s/naCn/$na3/g" ./run*

if   [ $nds -eq 1 ]; then
    xdpd_n ./run_start11 L0_$nam$na3 4
elif [ $nds -eq 2 ]; then
    xdpd_n ./run_start41 L1_$nam$na3 4
    sleep 20s
    xdpd_n ./run_start42 L2_$nam$na3 4
    xdpd_n ./run_start43 L3_$nam$na3 4
    xdpd_n ./run_start44 L4_$nam$na3 4
elif [ $nds -eq 3 ]; then
    xdpd_n ./run_start81 L1_$nam$na3 4 10
    sleep 10s
    xdpd_n ./run_start82 L2_$nam$na3 4 10
    xdpd_n ./run_start83 L3_$nam$na3 4 10
    xdpd_n ./run_start84 L4_$nam$na3 4 10
    xdpd_n ./run_start85 L5_$nam$na3 4 11
    xdpd_n ./run_start86 L6_$nam$na3 4 11
    xdpd_n ./run_start87 L7_$nam$na3 4 11
    xdpd_n ./run_start88 L8_$nam$na3 4 11
else
    echo "wrong of ND-number"\!
    exit
fi
cp -r ../TBs_start.sh ./TBs_start.dat; cd ../
#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
