import FUNC
import itertools
import copy
import math
# import pandas as pd
import numpy as np
import WRITE_FILE

'''
# 非键参数类对应的特征分别为：
# name: 非键参数名称
# type: 非键参数类型 1:直接参与优化        2:参与优化，但自身通过LB规则确定    3:完全由LB规则直接确定     4: 来源于其他工作 
# type: 非键参数类型 5:BB-BB ep scaled   6:BB-SC ep scaled             7:SC-WO ep scaled


# mass: 非键参数质量(交叉相此项无意义)
# charge: 非键参数电荷(交叉相此用于判断生成table的方式)
# ep
# r0
# al
# be
'''


# 该类以及后续实例化的对象存储了p-OMFF蛋白力场中粗粒化珠子的 质量mass 电荷charge  以及非键参数
class NonbondedParameters:
    def __init__(self, name='NON', type=0, mass=0.000, charge=0, ep=0.000, r0=0.000, al=0.000, be=0.000):
        self.name = name
        self.type = int(type)
        self.mass = float(f"{mass:.3f}")
        self.charge = int(charge)
        self.ep = float(f"{ep:.3f}")
        self.r0 = float(f"{r0:.3f}")
        self.al = float(f"{al:.3f}")
        self.be = float(f"{be:.3f}")


Set_NB = NonbondedParameters

############# 自身参数 ##############
#####       Name   Type  Mass  Charge  ep     r0      al      be      #####
NC1P_NC1 = NC1_NC1P = \
    NC1 = Set_NB('NC1', 1, 28.034, 0, 1.341, 0.463, 12.124, 13.953)  # 1.341	0.463	12.124	13.953
NC1P = Set_NB('NC1P', 1, 27.026, 0, 1.341, 0.463, 12.124, 13.953)  # 1.341	0.463	12.124	13.953
NC2 = Set_NB('NC2', 1, 43.069, 0, 1.520, 0.504, 11.861, 14.964)  # 1.520	0.504	11.861	14.964
COC = Set_NB('COC', 1, 43.045, 0, 1.764, 0.535, 7.951, 12.136)  # 1.764	0.535	 7.951	12.136
CO1P_CO1 = CO1_CO1P = \
    CO1 = Set_NB('CO1', 1, 28.010, 0, 1.802, 0.455, 6.087, 12.522)  # 1.802	0.455	 6.087	12.522
CO1P = Set_NB('CO1P', 1, 28.010, 0, 1.802, 0.455, 6.087, 12.522)  # 1.802	0.455	 6.087	12.522
CO2 = Set_NB('CO2', 1, 28.010, 0, 1.709, 0.487, 6.338, 7.801)  # 1.709	0.487	 6.338	 7.801

CS = Set_NB('CS', 1, 47.095, 0, 1.784, 0.492, 9.537, 14.511)  # 1.784	0.492	9.537	14.511
C3S = Set_NB('C3S', 1, 75.149, 0, 2.259, 0.568, 11.696, 13.387)  # 2.259	0.568	11.696	13.387
COH = Set_NB('COH', 1, 31.034, 0, 1.948, 0.479, 8.175, 11.300)  # 1.948	0.479	8.175	11.300
C2OH = Set_NB('C2OH', 1, 45.061, 0, 2.039, 0.539, 10.651, 11.918)  # 2.039	0.539	10.651	11.918
C4L = Set_NB('C4L', 1, 57.115, 0, 1.757, 0.574, 13.740, 15.456)  # 1.757	0.574	13.740	15.456
C4I = Set_NB('C4I', 1, 57.115, 0, 1.722, 0.595, 13.731, 17.634)  # 1.722	0.595	13.731	17.634
C3P = Set_NB('C3P', 4, 42.081, 0, 1.050, 0.540, 12.000, 14.000)  # 1.050	0.540	12.000	14.000
C3V = Set_NB('C3V', 4, 43.089, 0, 1.050, 0.580, 10.000, 16.000)  # 1.050	0.580	10.000	16.000
C2NO = Set_NB('C2NO', 1, 58.060, 0, 2.696, 0.584, 7.494, 9.355)  # 2.696	0.584	 7.494	 9.355
C3NO = Set_NB('C3NO', 1, 72.087, 0, 2.615, 0.630, 7.494, 9.355)  # 2.615	0.630	 7.494   9.355
C2T = Set_NB('C2T', 1, 26.038, 0, 0.693, 0.491, 8.284, 16.289)  # 0.693	0.491	 8.284	16.289
C3T = Set_NB('C3T', 1, 39.057, 0, 1.081, 0.524, 10.853, 13.241)  # 1.081	0.524	10.853	13.241
C2OR = Set_NB('C2OR', 1, 42.037, 0, 1.857, 0.460, 10.651, 11.918)  # 1.857	0.460	10.651	11.918
C2NR = Set_NB('C2NR', 1, 39.037, 0, 1.297, 0.526, 11.861, 14.964)  # 1.297	0.526	11.861	14.964
# C3B在蛋白体系中不存在
C3B = Set_NB('C3B', 1, 0.000, 0, 0.987, 0.543, 8.463, 16.810)  # 0.987	0.543	8.463	16.810
CTC = Set_NB('CTC', 1, 26.038, 0, 0.782, 0.477, 9.671, 13.212)  # 0.782	0.477	9.671	13.212
NCD = Set_NB('NCD', 1, 27.026, 0, 1.084, 0.420, 10.984, 13.111)  # 1.084	0.420	10.984	13.111
NCR = Set_NB('NCR', 1, 28.034, 0, 1.631, 0.457, 11.251, 19.128)  # 1.631	0.457	11.251	19.128

# 带电的四种珠子
C2A = Set_NB('C2A', 1, 58.037, -1, 2.051, 0.535, 7.842, 9.493)  # 2.051	0.535	 7.842	 9.493
C3A = Set_NB('C3A', 1, 72.064, -1, 2.167, 0.609, 6.890, 9.463)  # 2.167	0.609	 6.890	 9.463
CNH3 = Set_NB('CNH3', 1, 31.058, 1, 1.341, 0.463, 12.124, 13.953)  # 1.341	0.463	12.124	13.953
GDM = Set_NB('GDM', 1, 59.071, 1, 2.103, 0.500, 7.494, 9.355)  # 2.103	0.500	 7.494	 9.355

# 其他
C3 = Set_NB('C3', 4, 42.081, 0, 1.163, 0.525, 11.442, 11.907)  # 1.163	0.525	11.442	11.907
WO = Set_NB('WO', 4, 0.000, 1, 2.103, 0.594, 7.494, 9.355)  # 2.103	0.594	7.494	9.355
NC = Set_NB('NC', 4, 0.000, 1, 2.866, 0.570, 7.494, 9.355)  # 2.866	0.570	7.494	9.355
CC = Set_NB('CC', 4, 0.000, 1, 2.224, 0.679, 7.494, 9.355)  # 2.224	0.679	7.494	9.355

############# B-PCGW参数 ##############
#####################       Name  Type  Mass  Charge  ep     r0      al      be      #####
NC1P_WO = WO_NC1P = \
    NC1_WO = WO_NC1 = Set_NB('NC1_WO', 1, 0.000, 0, 2.390, 0.564, 9.532, 11.425)  # 2.390	0.564	9.532	11.425
NC2_WO = WO_NC2 = Set_NB('NC2_WO', 1, 0.000, 0, 2.492, 0.589, 9.428, 11.832)  # 2.492	0.589	9.428	11.832
COC_WO = WO_COC = Set_NB('COC_WO', 1, 0.000, 0, 1.730, 0.558, 7.860, 10.436)  # 1.730	0.558	7.860	10.436
CO1P_WO = WO_CO1P = \
    CO1_WO = WO_CO1 = Set_NB('CO1_WO', 1, 0.000, 0, 1.427, 0.574, 7.018, 10.542)  # 1.427	0.574	7.018	10.542
CO2_WO = WO_CO2 = Set_NB('CO2_WO', 1, 0.000, 0, 1.427, 0.574, 7.018, 10.542)  # 1.427	0.574	7.018	10.542
CS_WO = WO_CS = Set_NB('CS_WO', 1, 0.000, 0, 1.540, 0.506, 8.454, 11.651)  # 1.540	0.506	8.454	11.651
C3S_WO = WO_C3S = Set_NB('C3S_WO', 1, 0.000, 0, 1.933, 0.568, 9.362, 11.191)  # 1.933	0.568	9.362	11.191
COH_WO = WO_COH = Set_NB('COH_WO', 1, 0.000, 0, 2.007, 0.512, 7.827, 10.282)  # 2.007	0.512	7.827	10.282
C2OH_WO = WO_C2OH = Set_NB('C2OH_WO', 1, 0.000, 0, 2.168, 0.521, 8.934, 10.559)  # 2.168	0.521	8.934	10.559
C4L_WO = WO_C4L = Set_NB('C4L_WO', 1, 0.000, 0, 1.402, 0.560, 10.158, 12.025)  # 1.402	0.560	10.158	12.025
C4I_WO = WO_C4I = Set_NB('C4I_WO', 1, 0.000, 0, 1.334, 0.544, 10.144, 12.844)  # 1.334	0.544	10.144	12.844
C3P_WO = WO_C3P = Set_NB('C3P_WO', 4, 0.000, 0, 1.030, 0.540, 9.483, 11.444)  # 1.030	0.540	9.483	11.444
C3V_WO = WO_C3V = Set_NB('C3V_WO', 4, 0.000, 0, 1.070, 0.560, 8.657, 12.234)  # 1.070	0.560	8.657	12.234
C2T_WO = WO_C2T = Set_NB('C2T_WO', 1, 0.000, 0, 0.895, 0.538, 7.879, 12.344)  # 0.895	0.538	7.879	12.344
C3T_WO = WO_C3T = Set_NB('C3T_WO', 1, 0.000, 0, 0.900, 0.559, 6.866, 11.130)  # 0.900	0.559	6.866	11.130
C3B_WO = WO_C3B = Set_NB('C3B_WO', 1, 0.000, 0, 1.146, 0.559, 7.964, 12.540)  # 1.146	0.559	7.964	12.540
CTC_WO = WO_CTC = Set_NB('CTC_WO', 1, 0.000, 0, 0.960, 0.530, 8.513, 11.117)  # 0.960	0.530	8.513	11.117
NCD_WO = WO_NCD = Set_NB('NCD_WO', 1, 0.000, 0, 1.564, 0.524, 9.073, 11.075)  # 1.564	0.524	9.073	11.075
NCR_WO = WO_NCR = Set_NB('NCR_WO', 1, 0.000, 0, 1.881, 0.530, 9.182, 13.377)  # 1.881	0.530	9.182	13.377

C2NO_WO = WO_C2NO = Set_NB('C2NO_WO', 2, 0.000, 0, 2.391, 0.589, 7.494, 9.355)  # 2.391	0.589	7.494	9.355
C3NO_WO = WO_C3NO = Set_NB('C3NO_WO', 2, 0.000, 0, 2.345, 0.612, 7.494, 9.355)  # 2.345	0.612	7.494	9.355
C2OR_WO = WO_C2OR = Set_NB('C2OR_WO', 2, 0.000, 0, 1.976, 0.527, 8.934, 10.559)  # 1.976	0.527	8.934	10.559
C2NR_WO = WO_C2NR = Set_NB('C2NR_WO', 2, 0.000, 0, 1.652, 0.560, 9.428, 11.832)  # 1.652	0.560	9.428	11.832

# 带电的四种珠子(charge类型为1)
C2A_WO = WO_C2A = Set_NB('C2A_WO', 1, 0.000, 1, 2.077, 0.534, 7.666, 9.424)  # 2.077	0.534	7.666	9.424
C3A_WO = WO_C3A = Set_NB('C3A_WO', 1, 0.000, 1, 2.135, 0.575, 7.186, 9.409)  # 2.135	0.575	7.186	9.409
CNH3_WO = WO_CNH3 = Set_NB('CNH3_WO', 1, 0.000, 1, 1.679, 0.492, 9.532, 11.425)  # 1.679	0.492	9.532	11.425
GDM_WO = WO_GDM = Set_NB('GDM_WO', 2, 0.000, 1, 2.103, 0.547, 7.494, 9.355)  # 2.103	0.547	7.494	9.355

# 其他
C3_WO = WO_C3 = Set_NB('C3_WO', 4, 0.000, 0, 1.093, 0.541, 9.260, 10.554)  # 1.093	0.541	9.260	10.554
NC_WO = WO_NC = Set_NB('NC_WO', 4, 0.000, 1, 2.455, 0.582, 7.494, 9.355)  # 2.455	0.582	7.494	9.355
CC_WO = WO_CC = Set_NB('CC_WO', 4, 0.000, 1, 2.163, 0.637, 7.494, 9.355)  # 2.163	0.637	7.494	9.355

############# B-抗衡离子间的参数（NA[NC] CL[CC]） ##############
#####################       Name  Type  Mass  Charge  ep     r0      al      be      #####
C2A_NC = NC_C2A = Set_NB('C2A_NC', 1, 0.000, 1, 2.200, 0.556, 7.666, 9.424)  # 2.200	0.556	7.666	9.424
C3A_NC = NC_C3A = Set_NB('C3A_NC', 1, 0.000, 1, 1.940, 0.590, 7.186, 9.409)  # 1.940	0.590	7.186	9.409
CNH3_CC = CC_CNH3 = Set_NB('CNH3_CC', 1, 0.000, 1, 2.000, 0.540, 9.532, 11.425)  # 2.000	0.540	9.532	11.425
GDM_CC = CC_GDM = Set_NB('GDM_CC', 1, 0.000, 1, 2.725, 0.588, 7.494, 9.355)  # 2.725	0.588	7.494	9.355

############# 优化BB-SC过程中通过LB规则确定的交叉相 ##############
#####################       Name  Type  Mass  Charge  ep     r0      al      be      #####
NC1P_C3 = C3_NC1P = \
    NC1_C3 = C3_NC1 = Set_NB('NC1_C3', 2, 0.000, 0, 1.249, 0.494, 11.778, 12.889)  # 1.249	0.494	11.778	12.889
NC2_C3 = C3_NC2 = Set_NB('NC2_C3', 2, 0.000, 0, 1.330, 0.515, 11.650, 13.348)  # 1.330	0.515	11.650	13.348
COC_NC1P = NC1P_COC = \
    COC_NC1 = NC1_COC = Set_NB('COC_NC1', 2, 0.000, 0, 1.538, 0.499, 9.818, 13.013)  # 1.538	0.499	9.818	13.013
COC_NC2 = NC2_COC = Set_NB('COC_NC2', 2, 0.000, 0, 1.637, 0.520, 9.711, 13.476)  # 1.637	0.520	9.711	13.476
CO1P_NC1P = NC1P_CO1P = CO1P_NC1 = NC1_CO1P = CO1_NC1P = NC1P_CO1 = \
    CO1_NC1 = NC1_CO1 = Set_NB('CO1_NC1', 2, 0.000, 0, 1.555, 0.459, 8.591, 13.218)  # 1.555	0.459	8.591	13.218
CO2_NC2 = NC2_CO2 = Set_NB('CO2_NC2', 2, 0.000, 0, 1.612, 0.496, 8.670, 10.804)  # 1.612	0.496	8.670	10.804

C3S_C3 = C3_C3S = Set_NB('C3S_C3', 2, 0.000, 0, 1.621, 0.546, 11.568, 12.625)  # 1.621	0.546	11.568	12.625
COH_C3 = C3_COH = Set_NB('COH_C3', 2, 0.000, 0, 1.505, 0.502, 9.672, 11.600)  # 1.505	0.502	9.672	11.600
C2OH_C3 = C3_C2OH = Set_NB('C2OH_C3', 2, 0.000, 0, 1.540, 0.532, 11.039, 11.912)  # 1.540	0.532	11.039	11.912
C4L_C3 = C3_C4L = Set_NB('C4L_C3', 2, 0.000, 0, 1.429, 0.550, 12.538, 13.566)  # 1.429	0.550	12.538	13.566
C4I_C3 = C3_C4I = Set_NB('C4I_C3', 2, 0.000, 0, 1.415, 0.560, 12.534, 14.490)  # 1.415	0.560	12.534	14.490

C3T_C2T = C2T_C3T = Set_NB('C3T_C2T', 2, 0.000, 0, 0.866, 0.508, 9.482, 14.686)  # 0.866	0.508	9.482	14.686
C2OR_C2T = C2T_C2OR = Set_NB('C2OR_C2T', 2, 0.000, 0, 1.134, 0.476, 9.393, 13.933)  # 1.134	0.476	9.393	13.933
C2OR_C3T = C3T_C2OR = Set_NB('C2OR_C3T', 2, 0.000, 0, 1.417, 0.492, 10.752, 12.562)  # 1.417	0.492	10.752	12.562
C2NR_C2T = C2T_C2NR = Set_NB('C2NR_C2T', 2, 0.000, 0, 0.948, 0.509, 9.912, 15.612)  # 0.948	0.509	9.912	15.612
C2NR_C3T = C3T_C2NR = Set_NB('C2NR_C3T', 2, 0.000, 0, 1.184, 0.525, 11.346, 14.076)  # 1.184	0.525	11.346	14.076
CTC_C3B = C3B_CTC = Set_NB('CTC_C3B', 2, 0.000, 0, 0.879, 0.510, 9.047, 14.903)  # 0.879	0.510	9.047	14.903
CTC_C2T = C2T_CTC = Set_NB('CTC_C2T', 2, 0.000, 0, 0.736, 0.484, 8.951, 14.670)  # 0.736	0.484	8.951	14.670
NCD_C2T = C2T_NCD = Set_NB('NCD_C2T', 2, 0.000, 0, 0.867, 0.456, 9.539, 14.614)  # 0.867	0.456	9.539	14.614
NCR_C3B = C3B_NCR = Set_NB('NCR_C3B', 2, 0.000, 0, 1.269, 0.500, 9.758, 17.932)  # 1.269	0.500	9.758	17.932

############# 单独优化的交叉相 ##############
#####################       Name  Type  Mass  Charge  ep     r0      al      be      #####
COC_C3 = C3_COC = Set_NB('COC_C3', 1, 0.000, 0, 1.344, 0.500, 17.086, 19.130)  # 1.344	0.500	17.086	19.130
CO1P_C3 = C3_CO1P = CO1_C3 = C3_CO1 = Set_NB('CO1_C3', 1, 0.000, 0, 1.136, 0.472, 11.575,
                                             13.759)  # 1.136	0.472	11.575	13.759
CO2_C3 = C3_CO2 = Set_NB('CO2_C3', 1, 0.000, 0, 1.136, 0.472, 11.575, 13.759)  # 1.136	0.472	11.575	13.759
C2A_C3 = C3_C2A = Set_NB('C2A_C3', 1, 0.000, 0, 1.735, 0.522, 9.222, 12.209)  # 1.735	0.522	9.222	12.209
C3A_C3 = C3_C3A = Set_NB('C3A_C3', 1, 0.000, 0, 1.602, 0.557, 7.751, 9.538)  # 1.602	0.557	7.751	9.538


############# BB-BB直接使用LB规则计算出的交叉相 ##############
#####################       Name  Type  Mass  Charge  ep     r0      al      be      #####
COC_CO1P = CO1P_COC = \
    COC_CO1 = CO1_COC = Set_NB('COC_CO1', 2, 0.000, 0, 1.783, 0.495, 6.957, 12.327)  # 1.783	0.495	6.957	12.327
NC2_NC1P = NC1P_NC2 = \
    NC2_NC1 = NC1_NC2 = Set_NB('NC1_NC2', 2, 0.000, 0, 1.428, 0.484,11.992, 14.450)  # 1.428	0.484	11.992	14.450
CO2_NC1P = NC1P_CO2 = \
    CO2_NC1 = NC1_CO2 = Set_NB('NC1_CO2', 2, 0.000, 0, 1.514, 0.475, 8.766, 10.433)  # 1.514	0.475	8.766	10.433
NC2_CO1P = CO1P_NC2 = \
    NC2_CO1 = CO1_NC2 = Set_NB('NC2_CO1', 2, 0.000, 0, 1.655, 0.480, 8.497, 13.689)  # 1.655	0.480	8.497	13.689
CO2_CO1P = CO1P_CO2 = \
    CO2_CO1 = CO1_CO2 = Set_NB('CO1_CO2', 2, 0.000, 0, 1.755, 0.471, 6.211,  9.844)  # 1.755	0.471	6.211	9.884
COC_CO2 = CO2_COC = Set_NB('COC_CO2', 2, 0.000, 0, 1.736, 0.511, 7.099, 9.730)  # 1.736	0.511	7.099	9.730





################## 针对真实短肽体系聚集情况，对某些相互对的ep进行缩放，缩放因子scaled_factor ###################

##### BB(only NC)_WO 添加的 scaled_factor #####
scaled_factor_BB_WO = {('NC1', 'WO'): 0.578,

                       ('NC2', 'WO'): 0.600,
                       }







##### BB_BB 添加的 scaled_factor #####
scaled_factor_BB_BB = {

                       # optimized from GLY2: PMF water > air
                       ('COC', 'COC'): 0.770,
                       ('NC1', 'NC1'): 0.770,
                       ('CO1', 'CO1'): 0.770,
                       # 这里NC1P和CO1P单独拿出来是因为，自身参数定义的时候不像含P交叉相使用浅拷贝而是单独定义，因此在scale时作为独立个体声明
                       ('NC1P', 'NC1P'): 0.770,
                       ('CO1P', 'CO1P'): 0.770,

                       ('COC', 'NC1'): 0.770,
                       ('CO1', 'COC'): 0.770,
                       ('CO1', 'NC1'): 0.770,


                       # optimized from ALA2: PMF water > air
                       ('NC2', 'NC2'): 0.730,
                       ('CO2', 'CO2'): 0.730,

                       ('CO2', 'NC2'): 0.730,

                       ('CO2', 'COC'): 0.730,
                       ('CO2', 'NC1'): 0.730,
                       ('CO1', 'CO2'): 0.730,
                       ('COC', 'NC2'): 0.730,
                       ('CO1', 'NC2'): 0.730,
                       ('NC1', 'NC2'): 0.730,


                       # NC1P/CO1P的影响

                       }

# 从外部输入的信息
sequence_input = input(f"蛋白序列（one_latter），用空格分隔: \n")
print(sequence_input)

# scaled_factor_input = float(input(f"缩放因子（scaled_factor）: \n"))
# print(scaled_factor_input)
# print(type(scaled_factor_input))

scaled_factor_input = 0

scaled_factor_input_1 = float(input(f"缩放因子（scaled_factor_SC-BB）: \n"))
print(scaled_factor_input_1)
scaled_factor_input_2 = float(input(f"缩放因子（scaled_factor_SC-WO）: \n"))
print(scaled_factor_input_2)

##### BB_SC 添加的 scaled_factor #####
scaled_factor_BB_SC = {
    # 1_ASN
    # ('COC', 'NC1'): 1.324,

    # 1_ASN
    # ('C2NO', 'BB_beads'): scaled_factor_input,
    ('C2NO', 'BB_beads'): 1.000,

    # 2_GLN
    ('C3NO', 'BB_beads'): 1.000,

    # 3_CYS
    ('CS', 'BB_beads'): 1.000,

    # 5_SER
    ('COH', 'BB_beads'): 1.000,

    # 6_THR
    ('C2OH', 'BB_beads'): 1.000,

    # 11_ASP
    ('C2A', 'BB_beads'): 1.000,

    # 12_GLU
    ('C3A', 'BB_beads'): 1.000,

    # 13_LYS
    # ('C3', 'BB_beads'): 1.390,
    ('CNH3', 'BB_beads'): 1.000,

    # 14_ARG
    # same C3 in LYS
    ('C3', 'BB_beads'): 1.000,
    ('GDM', 'BB_beads'): 1.000,

    # 17_HIS
    ('CTC', 'BB_beads'): 1.000,
    ('NCD', 'BB_beads'): 1.000,
    ('NCR', 'BB_beads'): 1.000,

    # 7_LEU
    ('C4L', 'BB_beads'): scaled_factor_input_1,

    # 8_ILE
    # ('C4I', 'BB_beads'): scaled_factor_input_1,

    # 9_VAL
    ('C3V', 'BB_beads'): scaled_factor_input_1,

    # 10_PRO
    # ('C3P', 'BB_beads'): scaled_factor_input_1,

}

##### SC_WO 添加的 scaled_factor #####
scaled_factor_SC_WO = {
    # 4_MET
    # ('C3S', 'WO'): scaled_factor_input_2,
    ('C3S', 'WO'): 1.000,

    # 7_LEU
    ('C4L', 'WO'): scaled_factor_input_2,

    # 8_ILE (like LEU)
    ('C4I', 'WO'): 1.000,

    # 9_VAL
    ('C3V', 'WO'): scaled_factor_input_2,

    # 10_PRO (like VAL)
    ('C3P', 'WO'): 1.000,


    # 15_PHE
    ('C2T', 'WO'): 1.000,
    ('C3T', 'WO'): 1.000,

    # 16_TYR
    #('C2T', 'WO'): 0.590,
    #('C3T', 'WO'): 0.590,
    ('C2OR', 'WO'): 1.000,

    # 18_TRP
    # ('C2T', 'WO'): 0.590,
    # ('C3T', 'WO'): 0.590,
    ('C2NR', 'WO'): 1.000,

}


# 对于极性/带电c(harged)p(olar)SC和非极性n(on)p(olar)SC之间 ep 的修正，(其余项依然使用组合规则)
# 注意这里面的参数是直接的ep，而不是scaled_factor!!!!!!
optimized_ep_between_cpSC_and_npSC = {

    # 1_ASN
    ('C2NO', 'nonpolar_beads'): 1.076,

    # 2_GLN
    ('C3NO', 'nonpolar_beads'): 1.131,

    # 3_CYS
    ('CS', 'nonpolar_beads'): 1.307,

    # 4_MET (C3已定义,和C4，C2的ep修正为同一值)
    ('C3S', 'nonpolar_beads'): 1.621,

    # 5_SER (C3已定义,和C4，C2的ep修正为同一值)
    ('COH', 'nonpolar_beads'): 1.505,

    # 6_THR (C3已定义,和C4，C2的ep修正为同一值)
    ('C2OH', 'nonpolar_beads'): 1.540,



    # 11_ASP (C3已定义,和C4，C2的ep修正为同一值)
    ('C2A', 'nonpolar_beads'): 1.735,

    # 12_GLU (C3已定义,和C4，C2的ep修正为同一值)
    ('C3A', 'nonpolar_beads'): 1.602,

    # 13_LYS (C3已定义,和C4，C2的ep修正为同一值)
    ('CNH3', 'nonpolar_beads'): 1.249,

    # 14_ARG
    ('GDM', 'nonpolar_beads'): 1.070,




    # 16_TYR
    ('C2OR', 'nonpolar_beads'): 1.078,

    # 17_HIS
    ('NCD', 'nonpolar_beads'): 0.940,
    ('NCR', 'nonpolar_beads'): 1.153,

    # 18_TRP
    ('C2NR', 'nonpolar_beads'): 1.046,

}



# 最后兜底，该list表明这些对使用组合规则
pairs_use_LB_compulsory = [('C3', 'CNH3'), ('C3', 'GDM')]








# 该类以及实例化的对象为了存储骨架二面角 BBBB dihedral angle，与非键参数的类的区别是，仅实例化一个，使用类中定义的方法添加元素，产生多个对象
class BB_DihedralParameters:
    def __init__(self):
        self.BB_Dihedral_dict = {}

    def add_params(self, types, params):
        self.BB_Dihedral_dict[types] = params

    def get_params(self, types):
        return self.BB_Dihedral_dict[types]


# 实例化一个对象作为存储骨架二面角参数容器
BB_Dihedral_database = BB_DihedralParameters()

# 将BBBB二面角参数导入

#### COC-NC-CO-NC total 9 ####
#################################  i      j      k      l      type    params  ##################
BB_Dihedral_database.add_params(('COC', 'NC1', 'CO1', 'NC1'), ['3', '3.766  -1.968 -10.262  -7.194  30.319 -12.766'])
BB_Dihedral_database.add_params(('COC', 'NC1', 'CO2', 'NC2'), ['3', '3.766  -1.968 -10.262  -7.194  30.319 -12.766'])

BB_Dihedral_database.add_params(('COC', 'NC2', 'CO2', 'NC2'), ['9', '317.0   2.1  1', ' 31.0  12.0  2'])
BB_Dihedral_database.add_params(('COC', 'NC1P', 'CO1', 'NC1'), ['9', '317.0   2.1  1', ' 31.0  12.0  2'])

BB_Dihedral_database.add_params(('COC', 'NC2', 'CO1', 'NC1'), ['9', '314.0   2.3  1', ' 38.3   9.2  2'])

BB_Dihedral_database.add_params(('COC', 'NC1P', 'CO1P', 'NC1P'), ['1', '292.0  30.0  1'])
BB_Dihedral_database.add_params(('COC', 'NC2', 'CO1P', 'NC1P'), ['1', '292.0  30.0  1'])

BB_Dihedral_database.add_params(('COC', 'NC1P', 'CO2', 'NC2'), ['9', '246.8   6.4  1', ' 26.7   8.6  2'])

BB_Dihedral_database.add_params(('COC', 'NC1', 'CO1P', 'NC1P'), ['3', '8.713  -8.460 -2.703  -13.543  1.678 18.550'])

#### NC-CO-NC-CO  total 27 ####
#################################  i      j      k      l      type    params  ##################
BB_Dihedral_database.add_params(('NC2', 'CO2', 'NC2', 'CO1'), ['1', '289.0  20.0  1'])
BB_Dihedral_database.add_params(('NC2', 'CO2', 'NC2', 'CO2'), ['1', '289.0  20.0  1'])
BB_Dihedral_database.add_params(('NC2', 'CO2', 'NC2', 'CO1P'), ['1', '289.0  20.0  1'])
BB_Dihedral_database.add_params(('NC1', 'CO2', 'NC2', 'CO1'), ['1', '289.0  20.0  1'])
BB_Dihedral_database.add_params(('NC1', 'CO2', 'NC2', 'CO2'), ['1', '289.0  20.0  1'])
BB_Dihedral_database.add_params(('NC1', 'CO2', 'NC2', 'CO1P'), ['1', '289.0  20.0  1'])

BB_Dihedral_database.add_params(('NC1', 'CO1', 'NC1', 'CO1'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])
BB_Dihedral_database.add_params(('NC1', 'CO1', 'NC1', 'CO2'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])
BB_Dihedral_database.add_params(('NC1', 'CO1', 'NC1', 'CO1P'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])
BB_Dihedral_database.add_params(('NC2', 'CO1', 'NC1', 'CO1'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])
BB_Dihedral_database.add_params(('NC2', 'CO1', 'NC1', 'CO2'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])
BB_Dihedral_database.add_params(('NC2', 'CO1', 'NC1', 'CO1P'), ['3', '5.912 -21.593  19.988   1.484 -13.303  18.328'])

BB_Dihedral_database.add_params(('NC1P', 'CO1P', 'NC1P', 'CO1'), ['1', '310.0  30.0  1'])
BB_Dihedral_database.add_params(('NC1P', 'CO1P', 'NC1P', 'CO2'), ['1', '310.0  30.0  1'])
BB_Dihedral_database.add_params(('NC1P', 'CO1P', 'NC1P', 'CO1P'), ['1', '310.0  30.0  1'])

BB_Dihedral_database.add_params(('NC2', 'CO1P', 'NC1P', 'CO1'), ['1', '290.0  30.0  1'])
BB_Dihedral_database.add_params(('NC2', 'CO1P', 'NC1P', 'CO2'), ['1', '290.0  30.0  1'])
BB_Dihedral_database.add_params(('NC2', 'CO1P', 'NC1P', 'CO1P'), ['1', '290.0  30.0  1'])

BB_Dihedral_database.add_params(('NC1P', 'CO2', 'NC2', 'CO1'), ['1', '305.0  20.0  1'])
BB_Dihedral_database.add_params(('NC1P', 'CO2', 'NC2', 'CO2'), ['1', '305.0  20.0  1'])
BB_Dihedral_database.add_params(('NC1P', 'CO2', 'NC2', 'CO1P'), ['1', '305.0  20.0  1'])

BB_Dihedral_database.add_params(('NC1P', 'CO1', 'NC1', 'CO1'), ['3', '4.659  -9.697 -3.412  6.214  6.150 3.190'])
BB_Dihedral_database.add_params(('NC1P', 'CO1', 'NC1', 'CO2'), ['3', '4.659  -9.697 -3.412  6.214  6.150 3.190'])
BB_Dihedral_database.add_params(('NC1P', 'CO1', 'NC1', 'CO1P'), ['3', '4.659  -9.697 -3.412  6.214  6.150 3.190'])

BB_Dihedral_database.add_params(('NC1', 'CO1P', 'NC1P', 'CO1'), ['1', '304.0  30.0  1'])
BB_Dihedral_database.add_params(('NC1', 'CO1P', 'NC1P', 'CO2'), ['1', '304.0  30.0  1'])
BB_Dihedral_database.add_params(('NC1', 'CO1P', 'NC1P', 'CO1P'), ['1', '304.0  30.0  1'])

#### CO-NC-CO-NC  total 9 ####
#################################  i      j      k      l      type    params  ##################
BB_Dihedral_database.add_params(('CO2', 'NC2', 'CO1', 'NC1'), ['9', '270.0   2.3  1', ' 21.0   8.0  2'])
BB_Dihedral_database.add_params(('CO2', 'NC2', 'CO2', 'NC2'), ['9', '270.0   2.3  1', ' 21.0   8.0  2'])

BB_Dihedral_database.add_params(('CO1', 'NC1', 'CO1', 'NC1'), ['3', '1.629  -6.079   7.111  -4.785   0.908   6.185'])
BB_Dihedral_database.add_params(('CO1', 'NC1', 'CO2', 'NC2'), ['3', '1.629  -6.079   7.111  -4.785   0.908   6.185'])

BB_Dihedral_database.add_params(('CO1P', 'NC1P', 'CO1P', 'NC1P'), ['1', '282.0  30.0  1'])

BB_Dihedral_database.add_params(('CO1P', 'NC1P', 'CO1', 'NC1'), ['9', '274.0   4.3  1', ' 14.0   9.0  2'])
BB_Dihedral_database.add_params(('CO1P', 'NC1P', 'CO2', 'NC2'), ['9', '274.0   4.3  1', ' 14.0   9.0  2'])

BB_Dihedral_database.add_params(('CO2', 'NC2', 'CO1P', 'NC1P'), ['1', '286.0  30.0  1'])

BB_Dihedral_database.add_params(('CO1', 'NC1', 'CO1P', 'NC1P'), ['3', '6.209 -15.345  2.155    7.006  1.328  6.910'])


# 在对象BB_Dihedral_database中的BB_Dihedral_dict字典收录了骨架二面角参数
# key值为包含四种珠子名称的元祖，如('CO1', 'NC1', 'CO1P', 'NC1P')，value值为二维list，list[0]存储二面角种类，list[1]存储二面角参数
# print(BB_Dihedral_database.BB_Dihedral_dict)
# print(BB_Dihedral_database.get_params(('COC', 'NC1', 'CO1', 'NC1'))[:])


# 该类以及实例化的对象为了存储包含侧链的键长、键角、二面角参数，每一种残基为一实例化对象，每个对象内都存储着对应残基的结构参数
class SC_BondedParameters:
    def __init__(self, name):
        self.resname = name
        self.SC_bond_length_dict = {}
        self.SC_bond_angle_dict = {}
        self.SC_dihedral_angle_dict = {}
        self.n_SC_bond_length = 0
        self.n_SC_bond_angle = 0
        self.n_SC_dihedral_angle = 0
        if self.resname == 'ALA' or self.resname == 'GLY':
            self.include_SC = False
        else:
            self.include_SC = True

    def add_bond_length_params(self, types, params):
        self.SC_bond_length_dict[types] = params
        self.n_SC_bond_length += 1

    def add_bond_angle_params(self, types, params):
        self.SC_bond_angle_dict[types] = params
        self.n_SC_bond_angle += 1

    def add_dihedral_angle_params(self, types, params):
        self.SC_dihedral_angle_dict[types] = params
        self.n_SC_dihedral_angle += 1

    def get_bond_length_params(self, types):
        return self.SC_bond_length_dict[types]

    def get_bond_angle_params(self, types):
        return self.SC_bond_angle_dict[types]

    def get_dihedral_angle_params(self, types):
        return self.SC_dihedral_angle_dict[types]


# 按照不同的残基种类读入侧链的结构参数
# GLY (无SC)
SC_structure_GLY = SC_BondedParameters('GLY')

# ALA (无SC)
SC_structure_ALA = SC_BondedParameters('ALA')

# 单珠子SC key的值为包含 相对位置 的元祖其中0表示与R相连的NC1/NC1P
# 1_ASN (fixed)
SC_structure_ASN = SC_BondedParameters('ASN')
#   键长  #############################   i   j   type    params  ##################
SC_structure_ASN.add_bond_length_params((0, 1), ['1', '0.308  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_ASN.add_bond_angle_params((-1, 0, 1), ['2', '  124.0   53.0'])  # BBS
SC_structure_ASN.add_bond_angle_params((1, 0, 2), ['2', '  107.0   78.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_ASN.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 44.0   2.9  1'])  # BBBS
SC_structure_ASN.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 67.0   1.9  1'])  # SBBB

# 2_GLN (fixed)
SC_structure_GLN = SC_BondedParameters('GLN')
#   键长  #############################   i   j   type    params  ##################
SC_structure_GLN.add_bond_length_params((0, 1), ['1', '0.349  2500'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_GLN.add_bond_angle_params((-1, 0, 1), ['2', '  112.0   53.0'])  # BBS
SC_structure_GLN.add_bond_angle_params((1, 0, 2), ['2', '  115.0   72.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_GLN.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 71.0   2.6  1'])  # BBBS
SC_structure_GLN.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 98.0   2.1  1'])  # SBBB

# 3_CYS (fixed)
SC_structure_CYS = SC_BondedParameters('CYS')
#   键长  #############################   i   j   type    params  ##################
SC_structure_CYS.add_bond_length_params((0, 1), ['1', '0.302  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_CYS.add_bond_angle_params((-1, 0, 1), ['2', '  140.0   92.0'])  # BBS
SC_structure_CYS.add_bond_angle_params((1, 0, 2), ['2', '  104.0   42.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_CYS.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 11.0   3.1  1'])  # BBBS
SC_structure_CYS.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 74.0   1.1  1'])  # SBBB

# 4_MET (fixed)
SC_structure_MET = SC_BondedParameters('MET')
#   键长  #############################   i   j   type    params  ##################
SC_structure_MET.add_bond_length_params((0, 1), ['1', '0.379  2500'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_MET.add_bond_angle_params((-1, 0, 1), ['2', '  114.0   46.0'])  # BBS
SC_structure_MET.add_bond_angle_params((1, 0, 2), ['2', '  104.0   67.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_MET.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 64.0   2.9  1'])  # BBBS
SC_structure_MET.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 68.0   2.0  1'])  # SBBB

# 5_SER (fixed)
SC_structure_SER = SC_BondedParameters('SER')
#   键长  #############################   i   j   type    params  ##################
SC_structure_SER.add_bond_length_params((0, 1), ['1', '0.266  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_SER.add_bond_angle_params((-1, 0, 1), ['2', '  134.0   51.0'])  # BBS
SC_structure_SER.add_bond_angle_params((1, 0, 2), ['2', '   82.0   66.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_SER.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 60.0   3.9  1'])  # BBBS
SC_structure_SER.add_dihedral_angle_params((1, 0, 2, 3), ['1', '135.0   2.5  1'])  # SBBB

# 6_THR (fixed)
SC_structure_THR = SC_BondedParameters('THR')
#   键长  #############################   i   j   type    params  ##################
SC_structure_THR.add_bond_length_params((0, 1), ['1', '0.267  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_THR.add_bond_angle_params((-1, 0, 1), ['2', '  158.0   81.0'])  # BBS
SC_structure_THR.add_bond_angle_params((1, 0, 2), ['2', '   77.0   72.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_THR.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 49.0   3.7  1'])  # BBBS
SC_structure_THR.add_dihedral_angle_params((1, 0, 2, 3), ['1', '147.0   2.8  1'])  # SBBB

# 7_LEU (fixed)
SC_structure_LEU = SC_BondedParameters('LEU')
#   键长  #############################   i   j   type    params  ##################
SC_structure_LEU.add_bond_length_params((0, 1), ['1', '0.332  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_LEU.add_bond_angle_params((-1, 0, 1), ['2', '  133.0   51.0'])  # BBS
SC_structure_LEU.add_bond_angle_params((1, 0, 2), ['2', '  104.0   70.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_LEU.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 46.0   3.1  1'])  # BBBS
SC_structure_LEU.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 40.0   0.9  1'])  # SBBB

# 8_ILE (fixed)
SC_structure_ILE = SC_BondedParameters('ILE')
#   键长  #############################   i   j   type    params  ##################
SC_structure_ILE.add_bond_length_params((0, 1), ['1', '0.296  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_ILE.add_bond_angle_params((-1, 0, 1), ['2', '  136.0   56.0'])  # BBS
SC_structure_ILE.add_bond_angle_params((1, 0, 2), ['2', '   93.0   82.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_ILE.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 54.0   3.3  1'])  # BBBS
SC_structure_ILE.add_dihedral_angle_params((1, 0, 2, 3), ['1', '126.0   2.0  1'])  # SBBB

# 9_VAL (fixed)
SC_structure_VAL = SC_BondedParameters('VAL')
#   键长  #############################   i   j   type    params  ##################
SC_structure_VAL.add_bond_length_params((0, 1), ['1', '0.268  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_VAL.add_bond_angle_params((-1, 0, 1), ['2', '  151.0   62.0'])  # BBS
SC_structure_VAL.add_bond_angle_params((1, 0, 2), ['2', '   83.0   66.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_VAL.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 52.0   3.1  1'])  # BBBS
SC_structure_VAL.add_dihedral_angle_params((1, 0, 2, 3), ['1', '129.0   2.7  1'])  # SBBB

# 10_PRO (fixed)
SC_structure_PRO = SC_BondedParameters('PRO')
#   键长  #############################   i   j   type    params  ##################
SC_structure_PRO.add_bond_length_params((0, 1), ['1', '0.197  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_PRO.add_bond_angle_params((-1, 0, 1), ['2', '  141.0  200.0'])  # BBS
SC_structure_PRO.add_bond_angle_params((1, 0, 2), ['2', '  118.0   90.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_PRO.add_dihedral_angle_params((-2, -1, 0, 1), ['1', '192.0   2.8  1'])  # BBBS
SC_structure_PRO.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 80.0   1.2  1'])  # SBBB

# 11_ASP (fixed)
SC_structure_ASP = SC_BondedParameters('ASP')
#   键长  #############################   i   j   type    params  ##################
SC_structure_ASP.add_bond_length_params((0, 1), ['1', '0.308  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_ASP.add_bond_angle_params((-1, 0, 1), ['2', '  142.0   88.0'])  # BBS
SC_structure_ASP.add_bond_angle_params((1, 0, 2), ['2', '  110.0   53.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_ASP.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 60.0   3.0  1'])  # BBBS
SC_structure_ASP.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 94.0   1.2  1'])  # SBBB

# 12_GLU (fixed)
SC_structure_GLU = SC_BondedParameters('GLU')
#   键长  #############################   i   j   type    params  ##################
SC_structure_GLU.add_bond_length_params((0, 1), ['1', '0.382  5000'])  # BS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_GLU.add_bond_angle_params((-1, 0, 1), ['2', '  130.0   46.0'])  # BBS
SC_structure_GLU.add_bond_angle_params((1, 0, 2), ['2', '  104.0   74.0'])  # SBB
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_GLU.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 63.0   3.1  1'])  # BBBS
SC_structure_GLU.add_dihedral_angle_params((1, 0, 2, 3), ['1', ' 69.0   1.3  1'])  # SBBB

# 双 珠子SC key的值为包含 相对位置 的元祖其中 0 表示与R相连的NC1/NC1P
# 13_LYS (fixed)
SC_structure_LYS = SC_BondedParameters('LYS')
#   键长  #############################   i   j   type    params  ##################
SC_structure_LYS.add_bond_length_params((0, 1), ['1', '0.314  2500'])  # BS
SC_structure_LYS.add_bond_length_params((1, 2), ['1', '0.313  5000'])  # SS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_LYS.add_bond_angle_params((-1, 0, 1), ['2', '  116.0   40.0'])  # BBS
SC_structure_LYS.add_bond_angle_params((1, 0, 3), ['2', '   97.0   50.0'])  # SBB

SC_structure_LYS.add_bond_angle_params((0, 1, 2), ['2', '  130.0   27.0'])  # BSS
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_LYS.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 66.0   3.0  1'])  # BBBS
SC_structure_LYS.add_dihedral_angle_params((1, 0, 3, 4), ['1', '122.0   2.6  1'])  # SBBB

# 14_ARG (fixed)
SC_structure_ARG = SC_BondedParameters('ARG')
#   键长  #############################   i   j   type    params  ##################
SC_structure_ARG.add_bond_length_params((0, 1), ['1', '0.312  2500'])  # BS
SC_structure_ARG.add_bond_length_params((1, 2), ['1', '0.369  5000'])  # SS
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_ARG.add_bond_angle_params((-1, 0, 1), ['2', '  120.0   40.0'])  # BBS
SC_structure_ARG.add_bond_angle_params((1, 0, 3), ['2', '  103.0   51.0'])  # SBB

SC_structure_ARG.add_bond_angle_params((0, 1, 2), ['2', '  132.0   30.0'])  # BSS
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_ARG.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 54.0   2.4  1'])  # BBBS
SC_structure_ARG.add_dihedral_angle_params((1, 0, 3, 4), ['1', ' 88.0   2.2  1'])  # SBBB

# 环状 SC key的值为包含 相对位置 的元祖其中 0 表示与R相连的NC1/NC1P
# 15_PHE (fixed)
SC_structure_PHE = SC_BondedParameters('PHE')
#   键长  #############################   i   j   type    params  ##################
SC_structure_PHE.add_bond_length_params((0, 1), ['1', '0.309  2500'])  # BS
SC_structure_PHE.add_bond_length_params((1, 2), ['1', '0.289 20000'])  # SS_ring_1-2
SC_structure_PHE.add_bond_length_params((2, 3), ['1', '0.222 20000'])  # BS_ring_2-3
SC_structure_PHE.add_bond_length_params((1, 3), ['1', '0.244 20000'])  # BS_ring_1-3
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_PHE.add_bond_angle_params((-1, 0, 1), ['2', '  130.0   55.0'])  # BBS
SC_structure_PHE.add_bond_angle_params((1, 0, 4), ['2', '   92.0   40.0'])  # SBB

SC_structure_PHE.add_bond_angle_params((0, 1, 2), ['2', '  137.0  102.0'])  # BSS_ring1-ring2
SC_structure_PHE.add_bond_angle_params((3, 1, 0), ['2', '  116.0   48.0'])  # SSB_ring3-ring1
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_PHE.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 26.0   3.4  1'])  # BBBS
SC_structure_PHE.add_dihedral_angle_params((1, 0, 4, 5), ['1', ' 88.0   2.1  1'])  # SBBB

# 16_TYR (fixed)
SC_structure_TYR = SC_BondedParameters('TYR')
#   键长  #############################   i   j   type    params  ##################
SC_structure_TYR.add_bond_length_params((0, 1), ['1', '0.309  2500'])  # BS
SC_structure_TYR.add_bond_length_params((1, 2), ['1', '0.352 20000'])  # SS_ring_1-2
SC_structure_TYR.add_bond_length_params((2, 3), ['1', '0.248 20000'])  # BS_ring_2-3
SC_structure_TYR.add_bond_length_params((1, 3), ['1', '0.248 20000'])  # BS_ring_1-3
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_TYR.add_bond_angle_params((-1, 0, 1), ['2', '  133.0   55.0'])  # BBS
SC_structure_TYR.add_bond_angle_params((1, 0, 4), ['2', '   94.0   40.0'])  # SBB

SC_structure_TYR.add_bond_angle_params((0, 1, 2), ['2', '  136.0  102.0'])  # BSS_ring1-ring2
SC_structure_TYR.add_bond_angle_params((3, 1, 0), ['2', '  116.0   60.0'])  # SSB_ring3-ring1
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_TYR.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 36.0   3.2  1'])  # BBBS
SC_structure_TYR.add_dihedral_angle_params((1, 0, 4, 5), ['1', ' 36.0   1.0  1'])  # SBBB

# 17_HIS (fixed)
SC_structure_HIS = SC_BondedParameters('HIS')
#   键长  #############################   i   j   type    params  ##################
SC_structure_HIS.add_bond_length_params((0, 1), ['1', '0.259  5000'])  # BS
SC_structure_HIS.add_bond_length_params((1, 2), ['1', '0.244 20000'])  # SS_ring_1-2
SC_structure_HIS.add_bond_length_params((2, 3), ['1', '0.193 20000'])  # BS_ring_2-3
SC_structure_HIS.add_bond_length_params((1, 3), ['1', '0.255 20000'])  # BS_ring_1-3
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_HIS.add_bond_angle_params((-1, 0, 1), ['2', '  131.0   43.0'])  # BBS
SC_structure_HIS.add_bond_angle_params((1, 0, 4), ['2', '   88.0   53.0'])  # SBB

SC_structure_HIS.add_bond_angle_params((0, 1, 2), ['2', '  120.0   70.0'])  # BSS_ring1-ring2
SC_structure_HIS.add_bond_angle_params((3, 1, 0), ['2', '  121.0   73.0'])  # SSB_ring3-ring1
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_HIS.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 33.0   3.2  1'])  # BBBS
SC_structure_HIS.add_dihedral_angle_params((1, 0, 4, 5), ['1', ' 74.0   1.0  1'])  # SBBB

# 18_TRP (fixed)
SC_structure_TRP = SC_BondedParameters('TRP')
#   键长  #############################   i   j   type    params  ##################
SC_structure_TRP.add_bond_length_params((0, 1), ['1', '0.312  5000'])  # BS
SC_structure_TRP.add_bond_length_params((1, 2), ['1', '0.221 20000'])  # SS_ring0-1 注意此处的ring0珠子为C3T，为第一个SC珠子
SC_structure_TRP.add_bond_length_params((2, 3), ['1', '0.288 20000'])  # SS_ring1-2
SC_structure_TRP.add_bond_length_params((3, 4), ['1', '0.221 20000'])  # BS_ring_2-3
SC_structure_TRP.add_bond_length_params((2, 4), ['1', '0.247 20000'])  # BS_ring_1-3
#   键角  ############################   i   j  k    type    params  ##################
SC_structure_TRP.add_bond_angle_params((-1, 0, 1), ['2', '  142.0   92.0'])  # BBS
SC_structure_TRP.add_bond_angle_params((1, 0, 5), ['2', '   76.0   93.0'])  # SBB

SC_structure_TRP.add_bond_angle_params((0, 1, 2), ['2', '  141.0  103.0'])  # BSS_ring0-ring1

SC_structure_TRP.add_bond_angle_params((1, 2, 3), ['2', '   90.0  200.0'])  # SSS_ring0-1-2 为了维持SC环上四珠子共面
SC_structure_TRP.add_bond_angle_params((4, 2, 1), ['2', '  180.0  200.0'])  # SSS_ring0-1-3 为了维持SC环上四珠子共面
#   二面角  ###############################   i   j  k  l   type    params  ##################
SC_structure_TRP.add_dihedral_angle_params((-2, -1, 0, 1), ['1', ' 41.0   4.3  1'])  # BBBS
SC_structure_TRP.add_dihedral_angle_params((1, 0, 5, 6), ['1', '144.0   2.1  1'])  # SBBB

# 为了方便管理上述生成的20种存储着SC结构参数的对象，使用字典以方便管理，在调用对应残基SC结构参数的时候
# 直接通过SC_structure_dict[残基名称][键长/键角/二面角_dict]可以索引到对应的dict,后续的调用与骨架二面角类似，通过key索引到对应的值
SC_structure_dict = {"GLY": SC_structure_GLY,
                     "ALA": SC_structure_ALA,
                     "ASN": SC_structure_ASN,
                     "GLN": SC_structure_GLN,
                     "CYS": SC_structure_CYS,
                     "MET": SC_structure_MET,
                     "SER": SC_structure_SER,
                     "THR": SC_structure_THR,
                     "LEU": SC_structure_LEU,
                     "ILE": SC_structure_ILE,
                     "VAL": SC_structure_VAL,
                     "PRO": SC_structure_PRO,
                     "ASP": SC_structure_ASP,
                     "GLU": SC_structure_GLU,
                     "LYS": SC_structure_LYS,
                     "ARG": SC_structure_ARG,
                     "PHE": SC_structure_PHE,
                     "TYR": SC_structure_TYR,
                     "HIS": SC_structure_HIS,
                     "TRP": SC_structure_TRP,
                     }

# print(SC_structure_ASN.n_SC_dihedral_angle)
# print(SC_structure_ASN.SC_dihedral_angle_dict)


# 蛋白质名称的相互转换(后续会用到的一个函数)
# print(FUNC.convert_aa('ALA'), FUNC.convert_aa('D'))


# 蛋白质序列的拆分
sequcence_one_letter = FUNC.spl(sequence_input)  # 'L L'
sequcence_three_letter = [FUNC.convert_aa(i) for i in sequcence_one_letter]
print(sequcence_one_letter)
print(sequcence_three_letter)

# 该字典存储了20种残基的骨架和侧链珠子的名称，注意骨架是按照N→C的顺序排列的，侧链珠子是按照侧链原子在残基中的顺序排列的
Bead_type_dict = {
    "ALA": FUNC.spl("CO2 NC2"),  # BB: CO2 NC2
    "GLY": FUNC.spl("CO1 NC1"),  # BB: CO1 NC1
    "PRO": FUNC.spl("CO1P NC1P" + " C3P"),  # BB: CO1P NC1P

    "ASN": FUNC.spl("CO1 NC1" + " C2NO"),
    "GLN": FUNC.spl("CO1 NC1" + " C3NO"),
    "CYS": FUNC.spl("CO1 NC1" + " CS"),
    "MET": FUNC.spl("CO1 NC1" + " C3S"),
    "SER": FUNC.spl("CO1 NC1" + " COH"),
    "THR": FUNC.spl("CO1 NC1" + " C2OH"),
    "LEU": FUNC.spl("CO1 NC1" + " C4L"),
    "ILE": FUNC.spl("CO1 NC1" + " C4I"),
    "VAL": FUNC.spl("CO1 NC1" + " C3V"),
    "ASP": FUNC.spl("CO1 NC1" + " C2A"),  # Charged Aspartic Acid -1
    "GLU": FUNC.spl("CO1 NC1" + " C3A"),  # Charged Glutamic Acid -1
    "LYS": FUNC.spl("CO1 NC1" + " C3 CNH3"),  # Charged Lysine +1
    "ARG": FUNC.spl("CO1 NC1" + " C3 GDM"),  # Charged Arginine +1

    "PHE": FUNC.spl("CO1 NC1" + " C3T C2T C2T"),
    "TYR": FUNC.spl("CO1 NC1" + " C3T C2OR C2T"),
    "TRP": FUNC.spl("CO1 NC1" + " C3T C2NR C2T C2T"),
    "HIS": FUNC.spl("CO1 NC1" + " CTC NCD NCR"),
}

# print(Bead_type_dict)

# 构建空 集合 nonbonded_type_pool，存储 不重复 的非键珠子类型
nonbonded_type_pool = set()
bead_sequence_2_dim = [Bead_type_dict[i] for i in sequcence_three_letter]
# 2为2维列表，1为降维后的一维列表，均未考虑封端头尾以及1号残基多出来的CO
bead_sequence_1_dim = [num for sublist in bead_sequence_2_dim for num in sublist]

# 删除1号残基的CO珠子,并在最后加上CO1，NC1珠子，WO珠子
bead_sequence_1_dim.pop(0)
bead_sequence_1_dim.insert(0, "COC")
bead_sequence_1_dim.extend(["CO1", "NC1"])

# 此时bead_sequence_1_dim存储的为纯蛋白序列（含侧链）

# 将bead_sequence_1_dim复制一份，命名为bead_sequence_1_dim_water_ions，用于添加水分子和离子
bead_sequence_1_dim_water_ions = copy.deepcopy(bead_sequence_1_dim)

# 加水
bead_sequence_1_dim_water_ions.extend(["WO"])

# 添加离子（计算体系的净电荷）
total_charge = sequcence_three_letter.count('LYS') + sequcence_three_letter.count('ARG') \
               - sequcence_three_letter.count('ASP') - sequcence_three_letter.count('GLU')

if total_charge > 0:
    # 补加阴离子CL
    bead_sequence_1_dim_water_ions.extend(['CC'])
elif total_charge < 0:
    # 补加阳离子NA
    bead_sequence_1_dim_water_ions.extend(['NC'])
else:
    pass

print('>>> Protein bead type <<<')
print(bead_sequence_1_dim, '\n')
print('>>> Protein bead type with water and ions (冗余) <<<')
print(bead_sequence_1_dim_water_ions, '\n')

# 将list转化为集合，去重
nonbonded_type_pool.update(bead_sequence_1_dim_water_ions)
# print(nonbonded_type_pool)
# 将集合转换为list，使其有序,并排序(确保相同序列产生的list中，珠子类型顺序一致)
nonbonded_type_pool_list = sorted(list(nonbonded_type_pool))
# 删除冗余的NC1P CO1P (目前还是把这两个珠子类型单独拿出来)
# nonbonded_type_pool_list.remove('NC1P')
# nonbonded_type_pool_list.remove('CO1P')
print('>>> Protein bead type with water and ions (非冗余+排序) <<<')
print(nonbonded_type_pool_list, '\n')

# 复制一份nonbonded_type_pool_list，存储为nonbonded_type_pool_list_add， 为了添加无相互作用的虚珠子
# 将不参与非键相互作用的WP，WN以及可能的离子中的钠离子：NP，NN，以及氯离子：CP，CP加入
nonbonded_type_pool_list_add = copy.deepcopy(nonbonded_type_pool_list)
nonbonded_type_pool_list_add.extend(['WP', 'WN'])
if 'NC' in nonbonded_type_pool_list_add:
    nonbonded_type_pool_list_add.extend(['NP', 'NN'])
if 'CC' in nonbonded_type_pool_list_add:
    nonbonded_type_pool_list_add.extend(['CP', 'CN'])
print('>>> Protein bead type with water and ions (非冗余+排序+不参与相互作用珠子) <<<')
print(nonbonded_type_pool_list_add, '\n')

# 从这里开始修正


# 检查自身参数集是否完备
print(">>> Self interaction parameters scan ... <<<")
for i in nonbonded_type_pool_list:
    if not i in globals():
        print(i + " is not defined!")
        exit('Program exit!')
    # 对于自身参数，也打个标记，虽然不调，主要是为了CO1P-CO1，NC1P-NC1做准备，因为其对应的CO1-CO1，NC1-NC1是自身参数
    globals()[i].if_scaled_ep = False

print("Self interaction parameters completed!")
print('---\n')



# 这一部分循环主要对特定的参数组进行scale处理:自身参数
# 这里要直接使用scale处理，因为BB-BB自身参数的变化会影响后续使用组合规则得到的交叉相、以及交叉相再scale
for i in nonbonded_type_pool_list:
    self_tuple = (i, i)
    print(self_tuple)
    # self_tuple = (NC1, NC1)

    self_name = i
    print(self_name)
    # self_name = 'NC1'

    #              BB-BB (自身参数)                    #
    if self_tuple in scaled_factor_BB_BB:
        # 添加if_scaled_ep属性，用于标记是否经过scaled_factor_BB_BB处理
        globals()[self_name].if_scaled_ep = True
        # 添加scaled_factor属性
        globals()[self_name].scaled_factor = scaled_factor_BB_BB[self_tuple]
        # 添加before_scaled_ep属性，用于标记处理前的ep值
        globals()[self_name].before_scaled_ep = globals()[self_name].ep
        # 添加after_scaled_ep属性，用于标记处理后的ep值（after = before * scaled_factor）
        globals()[self_name].after_scaled_ep = globals()[self_name].ep * scaled_factor_BB_BB[self_tuple]
        # 将BB-BB间的ep参数替换为scaled_factor_BB_BB对应的值
        globals()[self_name].ep = globals()[self_name].after_scaled_ep
        # 将type类型修改为5，代表使用scaled_factor_BB_BB处理过ep的相互作用
        globals()[self_name].type = 5

    # 由于是自身参数，无需交替名称检验
    # 因为带p的自身参数是单独指定的，无浅拷贝过程，因此无需特殊操作










# 检查交叉相参数，未定义的话直接使用组合规则生成
print(">>> Cross interaction parameters scan and generate ... <<<")
n_combo = 0
for combo in itertools.combinations(nonbonded_type_pool_list, 2):
    # 每个combo是包含两个元素的一维元组
    combo_name = combo[0] + "_" + combo[1]
    # print(combo_name)

    # 如果combo_name已经定义，则不需使用组合规则定义
    if combo_name in globals():
        # 对已经定义的 (并且不含CO1P/NC1P对)，仅仅需要打上False标签，为后续是否scale ep做准备
        # 对于含CO1P/NC1P对，标签都不用打，通过浅拷贝与去掉P的对一直保持一致，不单独操作
        if not (combo[0] in ['CO1P', 'NC1P'] or combo[1] in ['CO1P', 'NC1P']):
            globals()[combo_name].if_scaled_ep = False


    # 对于未定义的，先检查combo中包含CO1P/NC1P珠子，使用浅拷贝拷贝不带P的combo，如NC1P_COC就仅浅拷贝NC1_COC
    else:
        # 注意，因为是拷贝，因此不对if_scaled_ep进行标注（修改）
        # 按照命名规则，需要拷贝的CO1P/NC1P珠子的组合，其拷贝需要的对应对 combo一般来说在之前的循环中已经定义了
        if combo[0] in ['CO1P', 'NC1P'] or combo[1] in ['CO1P', 'NC1P']:
            print(combo_name + " including CO1P/NC1P beads! making it equals to pairs without [P] ...")
            # combo_name_without_P为名称去掉[P]的combo_name
            combo_name_without_P = FUNC.delete_P_in_NC1PorCO1P(combo[0]) + "_" + FUNC.delete_P_in_NC1PorCO1P(combo[1])

            # 在浅拷贝之前先检查去掉P的combo_name类是否已经定义，按理来说应该已经直接定义/使用LB规则定义过了，如果都没有则会报错
            if not combo_name_without_P in globals():
                print(combo_name_without_P + " is not defined before shallow copy! Exiting this program ...")
                exit('Program exit!')

            # 浅拷贝
            globals()[combo_name] = globals()[combo_name_without_P]
            # print(combo_name, globals()[combo_name])
            # print(combo_name_without_P, globals()[combo_name_without_P])
            n_combo += 1

        # 对余下的 未经定义、并且不含NC1P/CO1P的对， 打上False标签，为后续是否scale ep做准备
        else:
            print(combo_name + " is not defined directly! Generating parameters using LB rules ...")
            print(combo[0], combo[1])
            # 未定义的先直接使用组合规则生成，再对某些收SC-SC scale影响的对做标注
            globals()[combo_name] = FUNC.LB_rules(globals().get(combo[0]), globals().get(combo[1]))

            # 对所有使用LB规则的对 打上False标签，为后续是否scale ep做准备
            globals()[combo_name].if_scaled_ep = False
            # print(globals()[combo_name].type)
            n_combo += 1










# 这一部分循环主要对特定的参数组进行scale处理:交叉相
for combo in itertools.combinations(nonbonded_type_pool_list, 2):
    # 每个combo是包含两个元素的一维元组 (仅含交叉相)
    combo_name = combo[0] + "_" + combo[1]
    # print(combo_name)

    # 下面部分是对原始参数的ep值进行scale，由于浅拷贝操作，带P的和不带P的已经绑定，因此带P的无需后续操作，直接跳出当前循环
    if combo[0] in ['CO1P', 'NC1P'] or combo[1] in ['CO1P', 'NC1P']:
        continue


    #              BB-BB                    #
    # 将BB-BB间的ep参数使用scaled_factor_BB_BB处理
    # scaled_factor_BB_BB为dict，key为包含2个元素的元祖（'A','B'）,value为对应的因子（1.000）
    # 该变量为交换元素位置的combo,用于检查该相互作用对是否在scaled_factor_BB_BB中
    swapped_combo = FUNC.swap_tuple(combo)

    #              BB-SC                    #
    # 将BB-SC间的ep参数使用scaled_factor_BB_SC处理
    # scaled_factor_BB_SC为dict，key为包含2个元素的元祖（'A','BB_beads'）,value为对应的因子（1.000）
    # 'BB_beads'仅为BB珠子的标注名称，本身不含有任何意义，也不存在相关参数
    # 使用函数处理一下，将NC/CO珠子替换为'BB_beads',方便后续筛选
    combo_for_BB_SC = FUNC.check_if_BB_beads(combo)
    # 交换一下，方便筛选
    swapped_combo_for_BB_SC = FUNC.swap_tuple(combo_for_BB_SC)


    #              cpSC-npSC                    #
    # 将极性/带电珠子cpSC和非极性珠子npSC间的ep参数修正（不是scaled_factor!）
    # optimized_ep_between_cpSC_and_npSC为dict，key为包含2个元素的元祖（'A','nonpolar_beads'）,value为对应的ep值（1.100）
    # 'nonpolar_beads'仅为非极性珠子npSC的标注名称，本身不含有任何意义，也不存在相关参数
    # 使用函数处理一下，将非极性珠子npSC珠子替换为'nonpolar_beads',方便后续筛选
    combo_for_cpSC_npSC = FUNC.check_if_nonpolar_beads(combo)
    # 交换一下，方便筛选
    swapped_combo_for_cpSC_npSC = FUNC.swap_tuple(combo_for_cpSC_npSC)


    # 对于同样属于ARG的C3和GDM，使用组合规则
    if (combo in pairs_use_LB_compulsory) or (swapped_combo in pairs_use_LB_compulsory):
        continue



    #              BB-BB                    #
    if combo in scaled_factor_BB_BB:
        # 添加if_scaled_ep属性，用于标记是否经过scaled_factor_BB_BB处理
        globals()[combo_name].if_scaled_ep = True
        # 添加scaled_factor属性
        globals()[combo_name].scaled_factor = scaled_factor_BB_BB[combo]
        # 添加before_scaled_ep属性，用于标记处理前的ep值
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 添加after_scaled_ep属性，用于标记处理后的ep值（after = before * scaled_factor）
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_BB_BB[combo]
        # 将BB-BB间的ep参数替换为scaled_factor_BB_BB对应的值
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        # 将type类型修改为5，代表使用scaled_factor_BB_BB处理过ep的相互作用
        globals()[combo_name].type = 5

    # 交换位置看看存不存在
    elif swapped_combo in scaled_factor_BB_BB:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = scaled_factor_BB_BB[swapped_combo]
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 在这一行有些区别，读取参数读的是swapped_combo
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_BB_BB[swapped_combo]
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        globals()[combo_name].type = 5


    #             BB-WO                    #
    # 因为NC1/2一定在WO前，不需要交换位置判断
    elif combo in scaled_factor_BB_WO:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = scaled_factor_BB_WO[combo]
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_BB_WO[combo]
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        globals()[combo_name].type = 9







    #             BB-SC                    #
    elif combo_for_BB_SC in scaled_factor_BB_SC:
        # 添加if_scaled_ep属性，用于标记是否经过scaled_factor_BB_SC处理
        globals()[combo_name].if_scaled_ep = True
        # 添加scaled_factor属性
        globals()[combo_name].scaled_factor = scaled_factor_BB_SC[combo_for_BB_SC]
        # 添加before_scaled_ep属性，用于标记处理前的ep值
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 添加after_scaled_ep属性，用于标记处理后的ep值（after = before * scaled_factor）
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_BB_SC[combo_for_BB_SC]
        # 将BB-BB间的ep参数替换为scaled_factor_BB_SC对应的值
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        # 将type类型修改为5，代表使用scaled_factor_BB_SC处理过ep的相互作用
        globals()[combo_name].type = 6

    # 交换位置看看存不存在
    elif swapped_combo_for_BB_SC in scaled_factor_BB_SC:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = scaled_factor_BB_SC[swapped_combo_for_BB_SC]
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 在这一行有些区别，读取参数读的是swapped_combo
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_BB_SC[swapped_combo_for_BB_SC]
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        globals()[combo_name].type = 6



    #             SC-WO                    #
    elif combo in scaled_factor_SC_WO:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = scaled_factor_SC_WO[combo]
        # 添加before_scaled_ep属性，用于标记处理前的ep值
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 添加after_scaled_ep属性，用于标记处理后的ep值（after = before * scaled_factor）
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_SC_WO[combo]
        # 将SC-WO间的ep参数替换为scaled_factor_SC_WO对应的值
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        # 将type类型修改为7，代表使用scaled_factor_SC_WO处理过ep的相互作用
        globals()[combo_name].type = 7

    # 交换位置看看存不存在
    elif swapped_combo in scaled_factor_SC_WO:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = scaled_factor_SC_WO[swapped_combo]
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 在这一行有些区别，读取参数读的是swapped_combo
        globals()[combo_name].after_scaled_ep = globals()[combo_name].ep * scaled_factor_SC_WO[swapped_combo]
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        globals()[combo_name].type = 7





    #             cpSC-npSC                    #
    elif combo_for_cpSC_npSC in optimized_ep_between_cpSC_and_npSC:
        globals()[combo_name].if_scaled_ep = True
        # 0仅为标记作用
        globals()[combo_name].scaled_factor = 0
        # 添加before_scaled_ep属性，用于标记处理前的ep值
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 添加after_scaled_ep属性，用于标记处理后的ep值（after = before * scaled_factor）
        globals()[combo_name].after_scaled_ep = optimized_ep_between_cpSC_and_npSC[combo_for_cpSC_npSC]
        # 将SC-WO间的ep参数替换为scaled_factor_SC_WO对应的值
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        # 将type类型修改为8，代表使用optimized_ep_between_cpSC_and_npSC处理过ep的相互作用
        globals()[combo_name].type = 8

    # 交换位置看看存不存在
    elif swapped_combo_for_cpSC_npSC in optimized_ep_between_cpSC_and_npSC:
        globals()[combo_name].if_scaled_ep = True
        globals()[combo_name].scaled_factor = 0
        globals()[combo_name].before_scaled_ep = globals()[combo_name].ep
        # 在这一行有些区别，读取参数读的是swapped_combo_for_cpSC_npSC
        globals()[combo_name].after_scaled_ep = optimized_ep_between_cpSC_and_npSC[swapped_combo_for_cpSC_npSC]
        globals()[combo_name].ep = globals()[combo_name].after_scaled_ep
        globals()[combo_name].type = 8










print('Total kinds of parameters using LB rules:', n_combo, '\n')

# 1.生成type的dataframe
type_list = []
# 添加A-A类型对以及对应的type，如[A, A, 1]
for i in nonbonded_type_pool_list:
    type_list.append([i, i, globals()[i].type])
# print(type_list)

# 添加交叉A-B类型对以及对应的type，如[A, A, 1]
for combo in itertools.combinations(nonbonded_type_pool_list, 2):
    type_list.append([combo[0], combo[1], globals()[combo[0] + "_" + combo[1]].type])
# print(type_list)


'''
# type_df 有三列，分别为Bead1, Bead2, type
type_df = pd.DataFrame(type_list, columns=['Bead_1', 'Bead_2', 'type'])
# print(type_df)
# 分类统计一下，因为每一个行的索引都是唯一的,如[A, B, *]这种仅出现一次，因此mean分析后汇总结果与原始df一致
type_df_matrix = type_df.groupby(['Bead_1', 'Bead_2']).mean().round().astype(int)
# type_df_matrix_mask为透视图，并且将不存在的对用数字0替代，因此透视图长相为三角矩阵
type_df_matrix_mask = type_df_matrix.unstack().fillna(0).astype(int)
# 相互作用二维图
print('>>> Interaction matrix <<<')
print('1： 直接优化，2：参与优化但使用LB确定，3：直接使用LB确定，4：使用已发表结果')
print(type_df_matrix_mask)

# 按照类型对df进行排序
# print(type_df.sort_values(ascending=False, by=['type', 'Bead_1', 'Bead_2'], inplace=False))

# 类型汇总结果(主要不同类型的type各有多少种，可以明白哪些是直接使用LB规则生成的)
type_df_count = type_df['type'].value_counts().sort_index(ascending=False)
print(type_df_count)
'''

# ########################### 从此处开始为生成protein.itp 所需要的流程 ################################

# print(bead_sequence_1_dim)
# print(sequcence_three_letter)

# # 生成atomnr_list, resnr_list, resid_list, NC_backbone_index_list
# atomnr_list: 珠子的编号，也就是珠子序号
# resnr_list: 珠子所在残基的编号
# resid_list: 珠子所在残基的名称
# NC_backbone_index_list: 标记每个残基骨架上NC1/NC1P的位置，从1开始递增，其余为0，作为SC珠子的定位锚点
atomnr_list = [i + 1 for i in range(len(bead_sequence_1_dim))]
resnr_list = []
resid_list = []
NC_backbone_index_list = []

# 一些初始的设置，如残基第一个编号设置为1
resnr_start = 1
resnr_list.append(resnr_start)
# 一些初始的设置，如残基名称的第一个设置为1（注意这个对应的不是肽链中的1号残基，而是N端的封端）
resid_list.append(' AC')
# COC珠子不为骨架NC1/NC1P，因此在NC_backbone_index_list中标记为0
NC_backbone_index_list.append(0)

# 生成resnr_list, resid_list, NC_backbone_index_list
# 按照肽链所包含的残基进行循环（第一层）
for i in sequcence_three_letter:
    resnr_start += 1
    # 针对每一个残基，对其所包含的所有珠子进行循环（包括BB珠子和SC珠子）
    for j in range(len(Bead_type_dict[i])):
        resnr_list.append(resnr_start)
        resid_list.append(i)
        # 如果当前珠子是i号残基的第二个珠子（一定为NC1/NC2/NC1P），则标记为i，否则标记为0
        if j == 1:
            NC_backbone_index_list.append(resnr_start - 1)
        else:
            NC_backbone_index_list.append(0)

# 删除上述三个list中第二个元素，因为肽链中第一个残基的骨架珠子仅有NC1/NC2/NC1P，无前面的CO，因此需要删掉
del (resnr_list[1], resid_list[1], NC_backbone_index_list[1])

# 补上肽链上倒数第二个珠子，C端结尾的CO1，对应的残基名称为COT
resnr_start += 1
resnr_list.append(resnr_start)
resid_list.append('COT')
NC_backbone_index_list.append(0)

# 补上肽链上最后一个珠子，C端结尾的NC1，对应的残基名称为NHM
resnr_start += 1
resnr_list.append(resnr_start)
resid_list.append('NHM')
NC_backbone_index_list.append(0)

# 想要了解可以输出出来看看
# print(bead_sequence_1_dim)
# print(atomnr_list)
# print(resnr_list)
# print(resid_list)
# print(NC_backbone_index_list)


# 该部分是为了生成骨架二面角所做的准备
# backbone_bead_sequence_1_dim 记录了仅骨架上的珠子（由N端到C端），backbone_atomnr_list则为对应的珠子序号（在蛋白中的位置）
backbone_bead_sequence_1_dim = []
backbone_atomnr_list = []
# 开始循环，读出每一个骨架NC珠子的位置，然后把NC和其前面的CO珠子的名称和位置分别保存下来（1号残基保存的是NC和前面的COC）
# 注意，在处理二面角的时候17种含SC的残基，其骨架均当做NC2和CO2处理，与ALA保持一致
for i in range(len(NC_backbone_index_list)):
    if NC_backbone_index_list[i] != 0:
        # index_in_three_letter该变量存储了第i号残基对应的index，第一个残基是0，第二个是1，以此类推
        index_in_three_letter = NC_backbone_index_list[i] - 1
        if sequcence_three_letter[index_in_three_letter] in ['PRO', 'GLY']:
            backbone_bead_sequence_1_dim.extend(bead_sequence_1_dim[i - 1:i + 1])
            backbone_atomnr_list.extend(atomnr_list[i - 1:i + 1])
        # 该部分为ALA和剩余17种残基的骨架处理，均为CO2和NC2
        else:
            backbone_bead_sequence_1_dim.extend(['CO2', 'NC2'])
            backbone_atomnr_list.extend(atomnr_list[i - 1:i + 1])

# 将头部珠子修正为COC(非GLY和PRO会有这么个问题)
backbone_bead_sequence_1_dim[0] = 'COC'

# 同样的把肽链同时也是骨架的结尾CO1和NC1补上
backbone_bead_sequence_1_dim.extend(bead_sequence_1_dim[-2:])
backbone_atomnr_list.extend(atomnr_list[-2:])

print(sequcence_three_letter)
print(bead_sequence_1_dim)
print(NC_backbone_index_list)
print(backbone_bead_sequence_1_dim)
print(backbone_atomnr_list)

##################################### 生成文件部分 #####################################

# 生成type_collection.dat文件(记录了所有相互作用对的类型)
# WRITE_FILE.write_type_collection_file()

# 生成ffnonbonded.itp文件
WRITE_FILE.write_ffnonbonded_file()

# 生成 生成table_A_B.xvg的文件
WRITE_FILE.write_make_table_file(globals())

# 生成mdp文件中的energygrps（所有种类珠子）和energygrp_table(不含无相互作用的珠子如WP，WN)
WRITE_FILE.make_energy_grps_table(globals())

# 生成protein.itp文件
WRITE_FILE.write_protein_top_file(globals())

'''
data = [['COC', 'COC', globals()['COC']],
        ['COC', 'NC1', globals()['COC_NC1']],
        ['NC1', 'NC1', globals()['COC']]]
df = pd.DataFrame(data)
print(df)
print(df[2][1].name)
'''
