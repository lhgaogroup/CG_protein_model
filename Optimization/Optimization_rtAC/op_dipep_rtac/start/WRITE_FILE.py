
# 生成type_collection.dat文件(记录了所有相互作用对的类型)
def write_type_collection_file():
    import __main__
    with open ("./type_collection.dat", "w") as file:
        # 相互作用对及其种类（原始）
        file.write('Original type list:\n')
        file.write(__main__.type_df.to_string())
        file.write('\n\n')
        # 相互作用对及其种类（排序）
        file.write('Sorted type list:\n')
        file.write(__main__.type_df.sort_values(ascending=False, by=['type', 'Bead_1', 'Bead_2'], inplace=False).to_string())
        file.write('\n\n')
        # 相互作用对及其种类（排序）的计数
        file.write('Type count:\n')
        file.write(__main__.type_df_count.to_string())
        file.write('\n\n')
        # 透视图
        file.write('Type matrix:\n')
        file.write(__main__.type_df_matrix_mask.to_string())

# 生成ffnonbonded.itp文件
def write_ffnonbonded_file():
    import __main__
    import itertools
    with open("./ffnonbonded.itp", "w", encoding='utf-8', newline='') as file:

        # 生成[ atomtypes ]项 该项需要涵盖所有在成键非键部分定义过的珠子，无论，具体体系里面用没用！！！主要针对成键
        file.write('[ atomtypes ]\n')
        file.write(';  name   mass charge ptype C   A\n')

        # 将体系内所有珠子加进来，包括不参与非键相互作用的WP，WN以及可能的离子中的钠离子：NP，NN，以及氯离子：CP，CP添加进[atomtypes]项
        for i in __main__.nonbonded_type_pool_list_add:
            file.write(f"{i:>7s}  0.000  0.000    A  0.0 0.0\n")

        # 将NC1P和CO1P补进来，防止bonded.itp里面没有这两个类型
        if not 'NC1P' in __main__.nonbonded_type_pool_list_add:
            file.write(f"   NC1P  0.000  0.000    A  0.0 0.0\n")
        if not 'CO1P' in __main__.nonbonded_type_pool_list_add:
            file.write(f"   CO1P  0.000  0.000    A  0.0 0.0\n")

        # 将NC2和CO2补进来，防止bonded.itp里面没有这两个类型
        if not 'NC2' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    NC2  0.000  0.000    A  0.0 0.0\n")
        if not 'CO2' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    CO2  0.000  0.000    A  0.0 0.0\n")

        # 将12种单珠子SC侧链珠子补进来，防止bonded.itp里面没有这两个类型
        if not 'C2NO' in __main__.nonbonded_type_pool_list_add:
            file.write(f"   C2NO  0.000  0.000    A  0.0 0.0\n")
        if not 'C3NO' in __main__.nonbonded_type_pool_list_add:
            file.write(f"   C3NO  0.000  0.000    A  0.0 0.0\n")
        if not 'CS' in __main__.nonbonded_type_pool_list_add:
            file.write(f"     CS  0.000  0.000    A  0.0 0.0\n")
        if not 'C3S' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C3S  0.000  0.000    A  0.0 0.0\n")
        if not 'COH' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    COH  0.000  0.000    A  0.0 0.0\n")
        if not 'C2OH' in __main__.nonbonded_type_pool_list_add:
            file.write(f"   C2OH  0.000  0.000    A  0.0 0.0\n")
        if not 'C4L' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C4L  0.000  0.000    A  0.0 0.0\n")
        if not 'C4I' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C4I  0.000  0.000    A  0.0 0.0\n")
        if not 'C3V' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C3V  0.000  0.000    A  0.0 0.0\n")
        if not 'C3P' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C3P  0.000  0.000    A  0.0 0.0\n")
        if not 'C2A' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C2A  0.000  0.000    A  0.0 0.0\n")
        if not 'C3A' in __main__.nonbonded_type_pool_list_add:
            file.write(f"    C3A  0.000  0.000    A  0.0 0.0\n")

        file.write('\n\n')

        # 生成[ nonbond_params ]项 （仅 有 相互作用的珠子对会出现在这里）
        file.write('[ nonbond_params ]\n')
        file.write(';i   j  func C A \n\n')
        # 生成相同珠子间相互作用对，如A  A   0.5   0.5
        file.write(';############self terms############\n')
        for i in __main__.nonbonded_type_pool_list:
            file.write(f"{i:>7s} {i:>7s} {1:>4} {0.5:>4.1f} {0.5:>4.1f}\n")
        file.write('\n')
        # 生成不同珠子间相互作用对，如A  B   0.5   0.5
        file.write(';############cross terms############\n')
        for combo in itertools.combinations(__main__.nonbonded_type_pool_list, 2):
            file.write(f"{combo[0]:>7s} {combo[1]:>7s} {1:>4} {0.5:>4.1f} {0.5:>4.1f}\n")
        file.write('\n\n')

# 生成 生成table_A_B.xvg的文件
def write_make_table_file(dict):
    import __main__
    import itertools

    with open("./make_tables.sh", "w", encoding='utf-8', newline='') as file:
        file.write('#!/bin/bash\n\n')
        file.write('chmod +x ./*;\n\n')

        # 生成table_A_A.xvg，注意：带电之间的table使用tableA生成，其余相互作用使用tableM生成
        for i in __main__.nonbonded_type_pool_list:
            file.write(f"echo -e \"{dict[i].ep:7.3f} {dict[i].r0:7.3f} {dict[i].al:7.3f} {dict[i].be:7.3f} 1.0 1.35\"")
            table_name = f"table_{i}_{i}.xvg"
            # 注意：带电之间的table使用tableA生成，其余相互作用使用tableM生成
            if dict[i].charge != 0:
                file.write(f" |./TableA; mv table.xvg {table_name:<20s}")
                file.write(f"  #  Type: {dict[i].type}")
                file.write('   Charge interaction!!!')
                if dict[i].if_scaled_ep:
                    file.write(f"   Scaled_factor: {dict[i].scaled_factor:7.3f}")
                    file.write(f"     Original ep: {dict[i].before_scaled_ep:7.3f}")
                file.write('\n')


            else:
                file.write(f" |./TableM; mv table.xvg {table_name:<20s}")
                file.write(f"  #  Type: {dict[i].type}")
                if dict[i].if_scaled_ep:
                    file.write(f"   Scaled_factor: {dict[i].scaled_factor:7.3f}")
                    file.write(f"     Original ep: {dict[i].before_scaled_ep:7.3f}")
                file.write('\n')
        file.write('\n\n')




        # 生成table_A_B.xvg，注意：带电之间的table使用tableA生成，其余相互作用使用tableM生成
        for combo in itertools.combinations(__main__.nonbonded_type_pool_list, 2):
            pair_name = f"{combo[0]}_{combo[1]}"
            table_name = f"table_{combo[0]}_{combo[1]}.xvg"
            file.write(f"echo -e \"{dict[pair_name].ep:7.3f} {dict[pair_name].r0:7.3f} {dict[pair_name].al:7.3f} {dict[pair_name].be:7.3f} 1.0 1.35\"")
            if dict[pair_name].charge != 0:
                file.write(f" |./TableA; mv table.xvg {table_name:<20s}")
                file.write(f"  #  Type: {dict[pair_name].type}")
                file.write('   Charge interaction!!!')
                if dict[pair_name].if_scaled_ep:
                    file.write(f"   Scaled_factor: {dict[pair_name].scaled_factor:7.3f}")
                    file.write(f"     Original ep: {dict[pair_name].before_scaled_ep:7.3f}")
                file.write('\n')
            else:
                file.write(f" |./TableM; mv table.xvg {table_name:<20s}")
                file.write(f"  #  Type: {dict[pair_name].type}")
                # 如果ep需要scale，则输出相关信息
                print(pair_name)
                print(dict[pair_name].if_scaled_ep)

                if dict[pair_name].if_scaled_ep:
                    # 对于scaled_factor为0标记的,直接修改ep的，仅输出修改之前的ep (例如极性/带电SC和非极性SC间的ep)
                    if dict[pair_name].scaled_factor == 0:
                        file.write(f"     Original ep: {dict[pair_name].before_scaled_ep:7.3f}")
                    # 其余由scaled_factor修改ep的，输出scaled_factor和修改之前的ep
                    else:
                        file.write(f"   Scaled_factor: {dict[pair_name].scaled_factor:7.3f}")
                        file.write(f"     Original ep: {dict[pair_name].before_scaled_ep:7.3f}")
                file.write('\n')



        file.write('\n\n')
        # 统一给没有相互作用的对
        file.write('echo -e "  0.000   0.000   0.000   0.000 1.0 1.35" |./TableM')
        file.write('  #  Type: None')
        file.write('   For none interaction pairs >_<!\n')

# 生成energy_grps_table.dat文件，用于修改mdp文件中的energygrps和energygrp_table
def make_energy_grps_table(dict):
    import __main__
    import itertools

    with open("./energy_grps_table.dat", "w", encoding='utf-8', newline='') as file:
        # energygrps项
        file.write('energygrps               = ')
        for i in __main__.nonbonded_type_pool_list_add:
            file.write(i + ' ')

        file.write('\n')

        # energygrp_table项
        file.write('energygrp_table          = ')
        for i in __main__.nonbonded_type_pool_list:
            file.write(f"{i} {i} ")

        for combo in itertools.combinations(__main__.nonbonded_type_pool_list, 2):
            pair_name = f"{combo[0]} {combo[1]}"
            file.write(f"{pair_name} ")

#生成protein.itp文件
def write_protein_top_file(dict):
    import __main__
    with open("./protein.itp", "w", encoding='utf-8', newline='') as file:

        # 生成[ moleculetype ]项 定义蛋白的名称和 排除 类型，本蛋白力场的非键排除设置为2!!!!!
        file.write('[ moleculetype ]\n')
        file.write('; molname  nrexcl\n')
        file.write('  Protein_A     2\n')

        file.write('\n')

        # 生成[ atoms ]项,主要确定type,charge和mass
        file.write('[ atoms ]\n')
        file.write(';    nr   type  resnr  resid   atom   cgnr  charge     mass')
        for i in range(len(__main__.bead_sequence_1_dim)):
            bead_name = __main__.bead_sequence_1_dim[i]
            file.write('\n')
            file.write(f"{dict['atomnr_list'][i]:>7d}")
            file.write(f"{dict['bead_sequence_1_dim'][i]:>7}")
            file.write(f"{dict['resnr_list'][i]:>7d}")
            file.write(f"{dict['resid_list'][i]:>7}")
            file.write(f"{dict['bead_sequence_1_dim'][i]:>7}")
            file.write(f"{dict['atomnr_list'][i]:>7d}")
            file.write(f"{dict[bead_name].charge:>8.3f}")
            # 这里注意GLY中的NC1,NCT所使用的NC1，以及其余的NC1，质量会有1-2的差别，需要区分开
            if dict['resid_list'][i] == 'GLY':
                file.write(f"{29.042:>9.3f}")
            elif dict['resid_list'][i] == 'NHM':
                file.write(f"{30.050:>9.3f}")
            else:
                file.write(f"{dict[bead_name].mass:>9.3f}")
        # 根据序列汇总蛋白所包含的净电荷
        file.write(f"{' ;  total charge:'}{dict['total_charge']:>3d}\n")


        #生成[ bonds ]项(1),生成的是骨架BB珠子间的连接，仅给出成键关系，参数由力场文件指定
        file.write('\n')
        file.write('[ bonds ]\n')
        file.write(';     i      j  funct     L0     kb    for BB!!!\n')
        # 骨架键长的逻辑比较简单，骨架珠子i~i+1挨个循环就行
        for i in range(len(__main__.backbone_bead_sequence_1_dim) - 1):
            file.write(f"{dict['backbone_atomnr_list'][i]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+1]:>7d}")
            file.write(f"{1:>7d}\n")

        # 生成[ bonds ]项(2),生成包含侧链SC珠子的连接，此部分一定不包括GLY和ALA，单珠子SC仅给出成键关系，其余将给出完整参数
        file.write('\n')
        file.write('[ bonds ]\n')
        file.write(';     i      j  funct     L0     kb    for SC!!!\n')
        for i in range(len(__main__.bead_sequence_1_dim)):
            # 首先找到每个骨架NC的位置
            if dict['NC_backbone_index_list'][i] != 0:
                # 找出标定的NC珠子对应的原子编号atomnr、残基种类resid、对应残基SC所包含的键长参数字典bond_length_dict，键长数n_bond
                atomnr = dict['atomnr_list'][i]
                resid = dict['resid_list'][i]
                bond_length_dict = dict['SC_structure_dict'][resid].SC_bond_length_dict
                n_bond = dict['SC_structure_dict'][resid].n_SC_bond_length

                #  将无SC的GLY和ALA剔除掉
                if dict['SC_structure_dict'][resid].include_SC:

                    # 对于one head SC, two bead SC, Ring SC, TRP_ring的情况，给出完整参数
                    n_num = 0
                    for key in bond_length_dict:
                        n_num += 1
                        file.write(f"{key[0] + atomnr:>7d}")
                        file.write(f"{key[1] + atomnr:>7d}")
                        file.write(f"{bond_length_dict[key][0]:>7}")
                        L0 = float(bond_length_dict[key][1].split()[0])
                        kb = int(bond_length_dict[key][1].split()[1])
                        file.write(f"{L0:>7.3f}")
                        file.write(f"{kb:>7d}")
                        # 如果已经到了最后一个键长，则加上注释,标记残疾种类
                        if n_num == n_bond:
                            file.write(f" ; {dict['NC_backbone_index_list'][i]:>5d}_{resid}\n")
                        else:
                            file.write('\n')




        # 生成[ angles ]项(1),生成的是骨架BBB珠子间的连接，仅给出成键关系，参数由力场文件指定
        file.write('\n')
        file.write('[ angles ]\n')
        file.write(';     i      j      k  funct    th0     ka    for BB!!!\n')
        # 骨架键角的逻辑比较简单，骨架珠子i~i+1~i+2挨个循环就行
        for i in range(len(__main__.backbone_bead_sequence_1_dim) - 2):
            file.write(f"{dict['backbone_atomnr_list'][i]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+1]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+2]:>7d}")
            file.write(f"{2:>7d}\n")

        # 生成[ angles ]项(2),生成包含侧链SC珠子的连接，此部分一定不包括GLY和ALA，单珠子SC仅给出成键关系，其余将给出完整参数
        file.write('\n')
        file.write('[ angles ]\n')
        file.write(';     i      j      k  funct    th0     ka    for SC!!!\n')
        for i in range(len(__main__.bead_sequence_1_dim)):
            # 首先找到每个骨架NC的位置（与SCbond中处理类似）
            if dict['NC_backbone_index_list'][i] != 0:
                # 找出标定的NC珠子对应的原子编号atomnr、残基种类resid、对应残基SC所包含的键角参数字典bond_angle_dict，键角数n_angle
                atomnr = dict['atomnr_list'][i]
                resid = dict['resid_list'][i]
                bond_angle_dict = dict['SC_structure_dict'][resid].SC_bond_angle_dict
                n_angle = dict['SC_structure_dict'][resid].n_SC_bond_angle

                #  将无SC的GLY和ALA剔除掉
                if dict['SC_structure_dict'][resid].include_SC:

                    # one bead SC, two bead SC, Ring SC, TRP_ring的情况，给出完整参数
                    n_num = 0
                    for key in bond_angle_dict:
                        n_num += 1
                        file.write(f"{key[0] + atomnr:>7d}")
                        file.write(f"{key[1] + atomnr:>7d}")
                        file.write(f"{key[2] + atomnr:>7d}")
                        file.write(f"{bond_angle_dict[key][0]:>7}")
                        th0 = float(bond_angle_dict[key][1].split()[0])
                        ka  = float(bond_angle_dict[key][1].split()[1])
                        file.write(f"{th0:>7.1f}")
                        file.write(f"{ka:>7.1f}")
                        # 如果已经到了最后一个键角，则加上注释,标记残疾种类
                        if n_num == n_angle:
                            file.write(f" ; {dict['NC_backbone_index_list'][i]:>5d}_{resid}\n")
                        else:
                            file.write('\n')



        # 生成[ dihedrals ]项(1),生成的是骨架BBBB珠子间的连接，这里给出完整参数
        file.write('\n')
        file.write('[ dihedrals ]\n')
        file.write(';funct=1    phi     kphi     n\n')
        file.write(';funct=3    c0~c5\n')
        file.write(';funct=9    phi_1   kphi_1   n_1\n')
        file.write(';           phi_2   kphi_2   n_2\n')
        file.write(';     i      j      k      l  funct    for BB!!!\n')
        # 骨架键角的逻辑比较简单，骨架珠子i~i+1~i+2~i+3挨个循环就行
        for i in range(len(__main__.backbone_bead_sequence_1_dim) - 3):
            file.write(f"{dict['backbone_atomnr_list'][i]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+1]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+2]:>7d}")
            file.write(f"{dict['backbone_atomnr_list'][i+3]:>7d}")
            # 由于二面角需要将具体的参数也写入，因此将二面角参数的类型type和具体参数取出来
            BB_dihedral_type = (dict['backbone_bead_sequence_1_dim'][i],
                                dict['backbone_bead_sequence_1_dim'][i+1],
                                dict['backbone_bead_sequence_1_dim'][i+2],
                                dict['backbone_bead_sequence_1_dim'][i+3])
            BB_dihedral_params = dict['BB_Dihedral_database'].get_params(BB_dihedral_type)
            # 根据不同二面角类型type，格式化输出一下
            if BB_dihedral_params[0] == '9':
                file.write(f"{BB_dihedral_params[0]:>7}")
                file.write(f"{BB_dihedral_params[1]:>20}{' ; Type 9'}")
                file.write('\n')
                file.write(f"{dict['backbone_atomnr_list'][i]:>7d}")
                file.write(f"{dict['backbone_atomnr_list'][i + 1]:>7d}")
                file.write(f"{dict['backbone_atomnr_list'][i + 2]:>7d}")
                file.write(f"{dict['backbone_atomnr_list'][i + 3]:>7d}")
                file.write(f"{BB_dihedral_params[0]:>7}")
                # 后面使用join是为了添加注释的时候写成诸如NC-NC-NC-NC的形式
                file.write(f"{BB_dihedral_params[2]:>20}{' ; '}{'-'.join(list(BB_dihedral_type))}\n")
            elif BB_dihedral_params[0] == '3':
                file.write(f"{BB_dihedral_params[0]:>7}")
                file.write(f"{BB_dihedral_params[1]:>51}{' ; '}{'-'.join(list(BB_dihedral_type))}\n")
            else:
                file.write(f"{BB_dihedral_params[0]:>7}")
                file.write(f"{BB_dihedral_params[1]:>20}{' ; '}{'-'.join(list(BB_dihedral_type))}\n")

        # 生成[ dihedrals ]项(2),生成包含侧链SC珠子的连接，此部分一定不包括GLY和ALA，所有成键关系均将给出完整参数
        file.write('\n')
        file.write('[ dihedrals ]\n')
        file.write(';     i      j      k      l  funct    for SC!!!\n')
        for i in range(len(__main__.bead_sequence_1_dim)):
            # 一号残基骨架仅有一个NC1珠子，仅有SBBB二面角
            if dict['NC_backbone_index_list'][i] == 1:
                # 找出标定的NC珠子对应的原子编号atomnr、残基种类resid、对应残基SC所包含的二面角参数字典dihedral_angle_dict，
                # 以及二面数n_dihedral（不同SC应该都是1）
                atomnr = dict['atomnr_list'][i]
                resid = dict['resid_list'][i]
                dihedral_angle_dict = dict['SC_structure_dict'][resid].SC_dihedral_angle_dict
                n_dihedral = dict['SC_structure_dict'][resid].n_SC_dihedral_angle

                #  将无SC的GLY和ALA剔除掉
                if dict['SC_structure_dict'][resid].include_SC:

                    # 所有情况给出成键关系，参数由力场指定
                    key = list(dihedral_angle_dict.keys())[1]
                    file.write(f"{key[0] + atomnr:>7d}")
                    file.write(f"{key[1] + atomnr:>7d}")
                    file.write(f"{key[2] + atomnr:>7d}")
                    file.write(f"{key[3] + atomnr:>7d}")
                    # type
                    file.write(f"{dihedral_angle_dict[key][0]:>7}")
                    # 具体参数
                    file.write(f"{dihedral_angle_dict[key][1]:>20}")
                    # 说明并换行
                    file.write(f" ; {dict['NC_backbone_index_list'][i]:>5d}_{resid}\n")



            # 后续的残基同时有BBBS和SBBB二面角
            if dict['NC_backbone_index_list'][i] >= 2:
                # 找出标定的NC珠子对应的原子编号atomnr、残基种类resid、对应残基SC所包含的二面角参数字典dihedral_angle_dict，
                # 以及二面数n_dihedral（不同SC应该都是1）
                atomnr = dict['atomnr_list'][i]
                resid = dict['resid_list'][i]
                dihedral_angle_dict = dict['SC_structure_dict'][resid].SC_dihedral_angle_dict
                n_dihedral = dict['SC_structure_dict'][resid].n_SC_dihedral_angle

                # 查找上一个NC珠子的编号，思路为找 值 为i-1元素对应的索引，由于原子序号是从1开始的，所以还需加1
                atomnr_previous_NC = dict['NC_backbone_index_list'].index(dict['NC_backbone_index_list'][i]-1)+1

                #  将无SC的GLY和ALA剔除掉
                if dict['SC_structure_dict'][resid].include_SC:

                    # 所有情况给出成键关系，参数由力场指定
                    n_num = 0
                    for key in dihedral_angle_dict:
                        n_num += 1
                        # 首先输出BBBS二面角，注意对于骨架上i-3珠子位置的处理
                        if n_num == 1:
                            # 这里就使用上一个NC的绝对位置，因为这个原子坐标和后续的相对关系受和他相连的SC所含珠子数目
                            file.write(f"{atomnr_previous_NC:>7d}")
                            file.write(f"{key[1] + atomnr:>7d}")
                            file.write(f"{key[2] + atomnr:>7d}")
                            file.write(f"{key[3] + atomnr:>7d}")
                            # type
                            file.write(f"{dihedral_angle_dict[key][0]:>7}")
                            # 具体参数
                            file.write(f"{dihedral_angle_dict[key][1]:>20}")

                        # 再输出SBBB二面角，这个时候骨架珠子的位置都可以用相对位置确定
                        else:
                            file.write(f"{key[0] + atomnr:>7d}")
                            file.write(f"{key[1] + atomnr:>7d}")
                            file.write(f"{key[2] + atomnr:>7d}")
                            file.write(f"{key[3] + atomnr:>7d}")
                            # type
                            file.write(f"{dihedral_angle_dict[key][0]:>7}")
                            # 具体参数
                            file.write(f"{dihedral_angle_dict[key][1]:>20}")

                        # 如果已经到了最后一个二面角，则加上注释,标记残疾种类
                        if n_num == n_dihedral:
                            file.write(f" ; {dict['NC_backbone_index_list'][i]:>5d}_{resid}\n")
                        else:
                            file.write('\n')



        # 生成[ exclusions ]项(1),生成的是骨架BBBB珠子间的连接，这里给出完整参数
        file.write('\n')
        file.write('[ exclusions ]\n')
        file.write(';only for 1-4 BB-BB interactions\n')
        file.write(';     i      j      k      \n')
        # 该list存贮了骨架珠子在完整结构中的位置(原子序号：从1开始)
        b_a_list = __main__.backbone_atomnr_list
        # 对每个骨架珠子进行循环
        for i in range(len(b_a_list)):
            # 记录参照珠子
            file.write(f"{b_a_list[i]:>7d}")

            # 判断i+3位置需不需要排除
            if i+3 in range(len(b_a_list)):
                file.write(f"{b_a_list[i+3]:>7d}")
            # 判断i-3位置需不需要排除
            if i-3 in range(len(b_a_list)):
                file.write(f"{b_a_list[i-3]:>7d}")

            file.write('\n')



















