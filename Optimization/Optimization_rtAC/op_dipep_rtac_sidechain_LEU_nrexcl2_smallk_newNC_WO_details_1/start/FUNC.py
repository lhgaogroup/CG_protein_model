import math


def LB_rules(obj_a, obj_b):
    cls = obj_a.__class__

    cross_name = obj_a.name + '_' + obj_b.name
    cross_type = 3
    cross_mass = 0.000
    cross_charge = obj_a.charge * obj_b.charge
    cross_ep = math.sqrt(obj_a.ep * obj_b.ep)
    cross_r0 = 0.5 * (obj_a.r0 + obj_b.r0)
    cross_al = math.sqrt(obj_a.al * obj_b.al)
    cross_be = math.sqrt(obj_a.be * obj_b.be)

    return cls(cross_name, cross_type, cross_mass, cross_charge, cross_ep, cross_r0, cross_al, cross_be)


# 1-letter amino acid code to 3-letter code
three_to_one = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

one_to_three = {v: k for k, v in three_to_one.items()}


def convert_aa(code):
    """
    氨基酸缩写转换函数
    :param code: 输入的三字母或单字母缩写（不区分大小写）
    :return: 对应的单字母或三字母缩写，输入无效时返回None
    """
    code = code.strip().upper()

    if len(code) == 3:
        return three_to_one.get(code, None)
    elif len(code) == 1:
        return one_to_three.get(code, None)
    else:
        return None


# Split a string
def spl(x):
    return x.split()


# Split each argument in a list
def nsplit(*x):
    return [i.split() for i in x]


# 将元祖的0和1号元素调换位置
def swap_tuple(t):
    return (t[1], t[0])


# 如果元组中含有骨架珠子，将其改名为BB_beads
def check_if_BB_beads(t):
    BB_beads = ['NC1', 'NC2', 'NC1P',
                'CO1', 'CO2', 'CO1P', 'COC'
                ]

    t_list = list(t)
    for i in range(len(t)):
        print('tlist_before', t_list)
        if t_list[i] in BB_beads:
            t_list[i] = 'BB_beads'
        print('tlist_after', t_list)
    return tuple(t_list)



# 如果元组中含有弱极性珠子，将其改名为nonpolar_beads
def check_if_nonpolar_beads(t):
    nonpolar_beads = ['C4L', 'C4I', 'C3V', 'C3P', 'C2T', 'C3T', 'CTC', 'C3']

    t_list = list(t)
    for i in range(len(t)):
        print('tlist_before', t_list)
        if t_list[i] in nonpolar_beads:
            t_list[i] = 'nonpolar_beads'
        print('tlist_after', t_list)
    return tuple(t_list)












# 将NC1P和CO1P改为NC1和CO1(如果只删掉P的话还有个C3P珠子会影响)
def delete_P_in_NC1PorCO1P(t):
    if t == 'NC1P':
        return 'NC1'
    elif t == 'CO1P':
        return 'CO1'
    else:
        return t




