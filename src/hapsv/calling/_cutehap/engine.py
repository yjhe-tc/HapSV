'''
 * All rights Reserved, Designed By HIT-Bioinformatics
 * @Title: cuteHap
 * @date: Feb. 20th 2026
 * @version V1.0.4
'''

import gc
import logging
import pickle
from multiprocessing import current_process

from .helpers import cigar, Seq, pre_mal
from .cuteHap_Description import parseArgs
from .cuteHap_resolveINDEL import run_ins, run_del
from .cuteHap_genotype import generate_output, Generation_VCF_header

dic_starnd = {1: '+', 2: '-'}
RefChangeOp=set([0,2,7,8])
signal = {1 << 2: 0, \
            1 >> 1: 1, \
            1 << 4: 2, \
            1 << 11: 3, \
            1 << 4 | 1 << 11: 4}
'''
    1 >> 1 means normal_foward read
    1 << 2 means unmapped read
    1 << 4 means reverse_complement read
    1 << 11 means supplementary alignment read
    1 << 4 | 1 << 11 means supplementary alignment with reverse_complement read
'''
def detect_flag(Flag):
    back_sig = signal[Flag] if Flag in signal else 0
    return back_sig

def analysis_inv(ele_1, ele_2, read_name, candidate, SV_size, hp_info):
    if ele_1[5] == '+':
        # +-
        if ele_1[3] - ele_2[3] >= SV_size:
            if ele_2[0] + 0.5 * (ele_1[3] - ele_2[3]) >= ele_1[1]:
                candidate.append(("++",
                                    ele_2[3],
                                    ele_1[3],
                                    read_name,
                                    "INV",
                                    ele_1[4],
                                    hp_info))
                # head-to-head
                # 5'->5'
        if ele_2[3] - ele_1[3] >= SV_size:
            if ele_2[0] + 0.5 * (ele_2[3] - ele_1[3]) >= ele_1[1]:
                candidate.append(("++",
                                    ele_1[3],
                                    ele_2[3],
                                    read_name,
                                    "INV",
                                    ele_1[4],
                                    hp_info))
                # head-to-head
                # 5'->5'
    else:
        # -+
        if ele_2[2] - ele_1[2] >= SV_size:
            if ele_2[0] + 0.5 * (ele_2[2] - ele_1[2]) >= ele_1[1]:
                candidate.append(("--",
                                    ele_1[2],
                                    ele_2[2],
                                    read_name,
                                    "INV",
                                    ele_1[4],
                                    hp_info))
                # tail-to-tail
                # 3'->3'
        if ele_1[2] - ele_2[2] >= SV_size:
            if ele_2[0] + 0.5 * (ele_1[2] - ele_2[2]) >= ele_1[1]:
                candidate.append(("--",
                                    ele_2[2],
                                    ele_1[2],
                                    read_name,
                                    "INV",
                                    ele_1[4],
                                    hp_info))
                # tail-to-tail
                # 3'->3'


def analysis_bnd(ele_1, ele_2, read_name, candidate, hp_info):
    '''
    *********Description*********
    *	TYPE A:		N[chr:pos[	*
    *	TYPE B:		N]chr:pos]	*
    *	TYPE C:		[chr:pos[N	*
    *	TYPE D:		]chr:pos]N	*
    *****************************
    '''
    if ele_2[0] - ele_1[1] <= 100:
        if ele_1[5] == '+':
            if ele_2[5] == '+':
                # +&+
                if ele_1[4] < ele_2[4]:
                    candidate.append(('A',
                                        ele_1[3],
                                        ele_2[4],
                                        ele_2[2],
                                        read_name,
                                        "TRA",
                                        ele_1[4],
                                        hp_info))
                    # N[chr:pos[
                else:
                    candidate.append(('D',
                                        ele_2[2],
                                        ele_1[4],
                                        ele_1[3],
                                        read_name,
                                        "TRA",
                                        ele_2[4],
                                        hp_info))
                    # ]chr:pos]N
            else:
                # +&-
                if ele_1[4] < ele_2[4]:
                    candidate.append(('B',
                                        ele_1[3],
                                        ele_2[4],
                                        ele_2[3],
                                        read_name,
                                        "TRA",
                                        ele_1[4],
                                        hp_info))
                    # N]chr:pos]
                else:
                    candidate.append(('B',
                                        ele_2[3],
                                        ele_1[4],
                                        ele_1[3],
                                        read_name,
                                        "TRA",
                                        ele_2[4],
                                        hp_info))
                    # N]chr:pos]
        else:
            if ele_2[5] == '+':
                # -&+
                if ele_1[4] < ele_2[4]:
                    candidate.append(('C',
                                        ele_1[2],
                                        ele_2[4],
                                        ele_2[2],
                                        read_name,
                                        "TRA",
                                        ele_1[4],
                                        hp_info))
                    # [chr:pos[N
                else:
                    candidate.append(('C',
                                        ele_2[2],
                                        ele_1[4],
                                        ele_1[2],
                                        read_name,
                                        "TRA",
                                        ele_2[4],
                                        hp_info))
                    # [chr:pos[N
            else:
                # -&-
                if ele_1[4] < ele_2[4]:
                    candidate.append(('D',
                                        ele_1[2],
                                        ele_2[4],
                                        ele_2[3],
                                        read_name,
                                        "TRA",
                                        ele_1[4],
                                        hp_info))
                    # ]chr:pos]N
                else:
                    candidate.append(('A',
                                        ele_2[3],
                                        ele_1[4],
                                        ele_1[2],
                                        read_name,
                                        "TRA",
                                        ele_2[4],
                                        hp_info))
                    # N[chr:pos[

def analysis_split_read(split_read, SV_size, RLength, read_name, candidate, MaxSize, query, hp_info, max_split_parts):
    '''
    read_start	read_end	ref_start	ref_end	chr	strand
    #0			#1			#2			#3		#4	#5
    '''
    SP_list = sorted(split_read, key = lambda x:x[0]) # S2S1/45338/ccs
    # print(read_name)
    # for i in SP_list:
    #     print(i)
    if len(SP_list) > 0:
        candidate["CLIP"].append((read_name,
                                    0,
                                    SP_list[0][2],
                                    SP_list[0][4],
                                    hp_info))
        candidate["CLIP"].append((read_name,
                                    1,
                                    SP_list[-1][3],
                                    SP_list[-1][4],
                                    hp_info))

    if len(split_read) > max_split_parts and max_split_parts != -1:
        return
    # detect INS involoved in a translocation
    trigger_INS_TRA = 0

    # Store Strands of INV

    if len(SP_list) == 2:
        ele_1 = SP_list[0]
        ele_2 = SP_list[1]
        if ele_1[4] == ele_2[4]:
            if ele_1[5] != ele_2[5]:
                analysis_inv(ele_1,
                                ele_2,
                                read_name,
                                candidate["INV"],
                                SV_size,
                                hp_info)

            else:
                # dup & ins & del
                a = 0
                if ele_1[5] == '-':
                    ele_1 = [RLength-SP_list[a+1][1], RLength-SP_list[a+1][0]]+SP_list[a+1][2:]
                    ele_2 = [RLength-SP_list[a][1], RLength-SP_list[a][0]]+SP_list[a][2:]
                    query = str(Seq(query).reverse_complement())

                if ele_1[3] - ele_2[2] >= SV_size:
                    if (ele_1[3] - ele_2[2])/5 > abs(ele_2[0] - ele_1[1]):
                        candidate["DUP"].append((ele_2[2],
                                            ele_1[3],
                                            read_name,
                                            "DUP",
                                            ele_2[4],
                                            hp_info))

                delta_length = ele_2[0] + ele_1[3] - ele_2[2] - ele_1[1]
                if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size and ele_2[3] > ele_1[3]:
                    if ele_2[2] - ele_1[3] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                        query_start_pos = max(ele_1[1]+int((ele_2[2]-ele_1[3])/2), 0)
                        candidate["INS"].append(((ele_2[2]+ele_1[3])/2,
                                            delta_length,
                                            read_name,
                                            str(query[query_start_pos:query_start_pos+delta_length]),
                                            "INS",
                                            ele_2[4],
                                            hp_info))
                delta_length = ele_2[2] - ele_2[0] + ele_1[1] - ele_1[3]
                if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size:
                    if ele_2[0] - ele_1[1] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                        candidate["DEL"].append((ele_1[3],
                                            delta_length,
                                            read_name,
                                            "DEL",
                                            ele_2[4],
                                            hp_info))

                if ele_2[2] - ele_1[3] >= SV_size and (ele_2[2] - ele_1[3] <= MaxSize or MaxSize == -1) and ele_2[0] - ele_1[1] >= SV_size and (ele_2[0] - ele_1[1] <= MaxSize or MaxSize == -1):
                    if min(ele_2[2] - ele_1[3], ele_2[0] - ele_1[1]) / max(ele_2[2] - ele_1[3], ele_2[0] - ele_1[1]) > 0.9:
                        candidate["CLIP"].append((read_name,
                                                    2,
                                                    ele_1[3],
                                                    ele_2[4],
                                                    hp_info))
                        candidate["CLIP"].append((read_name,
                                                    2,
                                                    ele_2[2],
                                                    ele_2[4],
                                                    hp_info))
        else:
            trigger_INS_TRA = 1

    else:
        # over three splits
        for a in range(len(SP_list[1:-1])):
            ele_1 = SP_list[a]
            ele_2 = SP_list[a+1]
            ele_3 = SP_list[a+2]

            if ele_1[4] == ele_2[4]:
                if ele_2[4] == ele_3[4]:
                    if ele_1[5] == ele_3[5] and ele_1[5] != ele_2[5]:
                        if ele_2[5] == '-':
                            # +-+
                            if ele_2[0] + 0.5 * (ele_3[2] - ele_1[3]) >= ele_1[1] and ele_3[0] + 0.5 * (ele_3[2] - ele_1[3]) >= ele_2[1]:
                                # No overlaps in split reads

                                if ele_2[2] >= ele_1[3] and ele_3[2] >= ele_2[3]:
                                    candidate["INV"].append(("++",
                                                        ele_1[3],
                                                        ele_2[3],
                                                        read_name,
                                                        "INV",
                                                        ele_1[4],
                                                        hp_info))
                                    # head-to-head
                                    # 5'->5'
                                    candidate["INV"].append(("--",
                                                        ele_2[2],
                                                        ele_3[2],
                                                        read_name,
                                                        "INV",
                                                        ele_1[4],
                                                        hp_info))
                                    # tail-to-tail
                                    # 3'->3'
                        else:
                            # -+-
                            if ele_1[1] <= ele_2[0] + 0.5 * (ele_1[2] - ele_3[3]) and ele_3[0] + 0.5 * (ele_1[2] - ele_3[3]) >= ele_2[1]:
                                # No overlaps in split reads
                                if ele_2[2] - ele_3[3] >= -50 and ele_1[2] - ele_2[3] >= -50:
                                    candidate["INV"].append(("++",
                                                        ele_3[3],
                                                        ele_2[3],
                                                        read_name,
                                                        "INV",
                                                        ele_1[4],
                                                        hp_info))
                                    # head-to-head
                                    # 5'->5'
                                    candidate["INV"].append(("--",
                                                        ele_2[2],
                                                        ele_1[2],
                                                        read_name,
                                                        "INV",
                                                        ele_1[4],
                                                        hp_info))
                                    # tail-to-tail
                                    # 3'->3'

                    if len(SP_list) - 3 == a:
                        if ele_1[5] != ele_3[5]:
                            if ele_2[5] == ele_1[5]:
                                # ++-/--+
                                analysis_inv(ele_2,
                                                ele_3,
                                                read_name,
                                                candidate["INV"],
                                                SV_size,
                                                hp_info)
                            else:
                                # +--/-++
                                analysis_inv(ele_1,
                                                ele_2,
                                                read_name,
                                                candidate["INV"],
                                                SV_size,
                                                hp_info)

                    if ele_1[5] == ele_3[5] and ele_1[5] == ele_2[5]:
                        # dup & ins & del
                        if ele_1[5] == '-':
                            ele_1 = [RLength-SP_list[a+2][1], RLength-SP_list[a+2][0]]+SP_list[a+2][2:]
                            ele_2 = [RLength-SP_list[a+1][1], RLength-SP_list[a+1][0]]+SP_list[a+1][2:]
                            ele_3 = [RLength-SP_list[a][1], RLength-SP_list[a][0]]+SP_list[a][2:]
                            query_res = str(Seq(query).reverse_complement())
                        else:
                            query_res = query

                        if ele_2[3] - ele_3[2] >= SV_size and ele_2[2] < ele_3[3] and (ele_2[3] - ele_3[2])/5 > abs(ele_3[0] - ele_2[1]):
                            candidate["DUP"].append((ele_3[2],
                                                ele_2[3],
                                                read_name,
                                                "DUP",
                                                ele_2[4],
                                                hp_info))

                        if a == 0:
                            if ele_1[3] - ele_2[2] >= SV_size and (ele_1[3] - ele_2[2])/5 > abs(ele_2[0] - ele_1[1]):
                                candidate["DUP"].append((ele_2[2],
                                                    ele_1[3],
                                                    read_name,
                                                    "DUP",
                                                    ele_2[4],
                                                    hp_info))

                        delta_length = ele_2[0] + ele_1[3] - ele_2[2] - ele_1[1]
                        if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size:
                            if ele_2[2] - ele_1[3] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                if ele_3[2] >= ele_2[3] and ele_2[3] > ele_1[3]:
                                    query_start_pos = max(ele_1[1]+int((ele_2[2]-ele_1[3])/2), 0)
                                    candidate["INS"].append(((ele_2[2]+ele_1[3])/2,
                                                        delta_length,
                                                        read_name,
                                                        str(query_res[query_start_pos:query_start_pos+delta_length]),
                                                        "INS",
                                                        ele_2[4],
                                                        hp_info))
                        delta_length = ele_2[2] - ele_2[0] + ele_1[1] - ele_1[3]
                        if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size:
                            if ele_2[0] - ele_1[1] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                if ele_3[2] >= ele_2[3]:
                                    candidate["DEL"].append((ele_1[3],
                                                        delta_length,
                                                        read_name,
                                                        "DEL",
                                                        ele_2[4],
                                                        hp_info))

                        if len(SP_list) - 3 == a:
                            ele_1 = ele_2
                            ele_2 = ele_3

                            delta_length = ele_2[0] + ele_1[3] - ele_2[2] - ele_1[1]
                            if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size and ele_2[3] > ele_1[3]:
                                if ele_2[2] - ele_1[3] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                    query_start_pos = max(ele_1[1]+int((ele_2[2]-ele_1[3])/2), 0)
                                    candidate["INS"].append(((ele_2[2]+ele_1[3])/2,
                                                        delta_length,
                                                        read_name,
                                                        str(query_res[query_start_pos:query_start_pos+delta_length]),
                                                        "INS",
                                                        ele_2[4],
                                                        hp_info))

                            delta_length = ele_2[2] - ele_2[0] + ele_1[1] - ele_1[3]
                            if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and ele_2[2] - ele_2[0] + ele_1[1] - ele_1[3] >= SV_size:
                                if ele_2[0] - ele_1[1] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                    candidate["DEL"].append((ele_1[3],
                                                        delta_length,
                                                        read_name,
                                                        "DEL",
                                                        ele_2[4],
                                                        hp_info))

                    if len(SP_list) - 3 == a and ele_1[5] != ele_2[5] and ele_2[5] == ele_3[5]:
                        ele_1 = ele_2
                        ele_2 = ele_3
                        ele_3 = None
                    if ele_3 == None or (ele_1[5] == ele_2[5] and ele_2[5] != ele_3[5]):
                        if ele_1[5] == '-':
                            ele_1 = [RLength-SP_list[a+1][1], RLength-SP_list[a+1][0]]+SP_list[a+1][2:]
                            ele_2 = [RLength-SP_list[a][1], RLength-SP_list[a][0]]+SP_list[a][2:]
                            query_res = str(Seq(query).reverse_complement())
                        else:
                            query_res = query
                        delta_length = ele_2[0] + ele_1[3] - ele_2[2] - ele_1[1]
                        if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size:
                            if ele_2[2] - ele_1[3] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                query_start_pos = max(ele_1[1]+int((ele_2[2]-ele_1[3])/2), 0)
                                candidate["INS"].append(((ele_2[2]+ele_1[3])/2,
                                                    delta_length,
                                                    read_name,
                                                    str(query_res[query_start_pos:query_start_pos+delta_length]),
                                                    "INS",
                                                    ele_2[4],
                                                    hp_info))

                        delta_length = ele_2[2] - ele_2[0] + ele_1[1] - ele_1[3]
                        if ele_1[3] - ele_2[2] < max(SV_size, delta_length/5) and delta_length >= SV_size:
                            if ele_2[0] - ele_1[1] <= max(100, delta_length/5) and (delta_length <= MaxSize or MaxSize == -1):
                                candidate["DEL"].append((ele_1[3],
                                                    delta_length,
                                                    read_name,
                                                    "DEL",
                                                    ele_2[4],
                                                    hp_info))

            else:
                trigger_INS_TRA = 1

    if len(SP_list) >= 3 and trigger_INS_TRA == 1:
        if SP_list[0][4] == SP_list[-1][4]:
            if SP_list[0][5] != SP_list[-1][5]:
                pass
            else:
                if SP_list[0][5] == '+':
                    ele_1 = SP_list[0]
                    ele_2 = SP_list[-1]
                    query_res = query
                else:
                    ele_1 = [RLength-SP_list[-1][1], RLength-SP_list[-1][0]]+SP_list[-1][2:]
                    ele_2 = [RLength-SP_list[0][1],RLength-SP_list[0][0]]+SP_list[0][2:]
                    query_res = str(Seq(query).reverse_complement())
                dis_ref = ele_2[2] - ele_1[3]
                dis_read = ele_2[0] - ele_1[1]
                delta_length = dis_read - dis_ref
                if abs(dis_ref) <= 100 and delta_length >= SV_size and (delta_length <= MaxSize or MaxSize == -1) and ele_2[3] > ele_1[3]: # max(100, delta_length/5)
                    query_start_pos = max(ele_1[1]+int(dis_ref/2), 0)
                    candidate["INS"].append(((ele_2[2] + ele_1[3]) / 2,
                                        delta_length,
                                        read_name,
                                        str(query_res[query_start_pos:query_start_pos+delta_length]),
                                        "INS",
                                        ele_2[4],
                                        hp_info))
                    trigger_INS_TRA = 0

                elif dis_ref <= -SV_size and abs(dis_read) < SV_size: # maybe need some extra condition
                    candidate["DUP"].append((ele_2[2],
                                        ele_1[3],
                                        read_name,
                                        "DUP",
                                        ele_2[4],
                                        hp_info))
                    trigger_INS_TRA = 0

    if trigger_INS_TRA == 1:
        for a in range(len(SP_list) - 1):
            ele_1 = SP_list[a]
            ele_2 = SP_list[a+1]
            analysis_bnd(ele_1, ele_2, read_name, candidate["TRA"], hp_info)

def acquire_clip_pos(deal_cigar):
    seq = list(cigar.Cigar(deal_cigar).items())
    if seq[0][1] == 'S':
        first_pos = seq[0][0]
    else:
        first_pos = 0
    if seq[-1][1] == 'S':
        last_pos = seq[-1][0]
    else:
        last_pos = 0

    bias = 0
    for i in seq:
        if i[1] == 'M' or i[1] == 'D' or i[1] == '=' or i[1] == 'X':
            bias += i[0]
    return [first_pos, last_pos, bias]

def organize_split_signal(primary_info, Supplementary_info, total_L, SV_size,
    min_mapq, max_split_parts, read_name, candidate, MaxSize, query, hp_info):
    split_read = list()
    if len(primary_info) > 0:
        split_read.append(primary_info)
        min_mapq = 0
    for i in Supplementary_info:
        seq = i.split(',')
        local_chr = seq[0]
        local_start = int(seq[1])
        local_cigar = seq[3]
        local_strand = seq[2]
        local_mapq = int(seq[4])
        if local_mapq >= min_mapq:
            local_set = acquire_clip_pos(local_cigar)
            if local_strand == '+':
                 split_read.append([local_set[0], total_L-local_set[1], local_start,
                     local_start+local_set[2], local_chr, local_strand])
            else:
                try:
                    split_read.append([local_set[1], total_L-local_set[0], local_start,
                        local_start+local_set[2], local_chr, local_strand])
                except:
                    pass
    analysis_split_read(split_read, SV_size, total_L, read_name, candidate, MaxSize, query, hp_info, max_split_parts)

def generate_combine_sigs(sigs, Chr_name, read_name, svtype, candidate, merge_dis, hp_info, Combine_sig_in_same_read_tot):
    if len(sigs) == 0:
        pass
    elif len(sigs) == 1:
        if svtype == 'INS':
            candidate.append((sigs[0][0],
                                            sigs[0][1],
                                            read_name,
                                            sigs[0][2],
                                            svtype,
                                            Chr_name,
                                            hp_info))
        else:
            candidate.append((sigs[0][0],
                                            sigs[0][1],
                                            read_name,
                                            svtype,
                                            Chr_name,
                                            hp_info))
    else:
        temp_sig = sigs[0]
        tot_i = 0
        while tot_i < len(Combine_sig_in_same_read_tot) and svtype != Combine_sig_in_same_read_tot[tot_i][2]:
            tot_i += 1 # find the first corresponding svtype
        if temp_sig[0] != Combine_sig_in_same_read_tot[tot_i][0]:
            print('combine ERROR!')
        if svtype == "INS":
            temp_sig += [sigs[0][0]]
            for i in sigs[1:]:
                tot_i += 1
                if Combine_sig_in_same_read_tot[tot_i][2] == "INS" and i[0] - temp_sig[3] <= (merge_dis if merge_dis > 0 else min(temp_sig[1], i[1], 30)):
                # if i[0] - temp_sig[3] <= min(min(50, i[1]), temp_sig[1]): # (i[1] + temp_sig[1])/2+10: # max(i[1], temp_sig[1])+10 # max(i[1], temp_sig[1])+10
                    temp_sig[1] += i[1]
                    temp_sig[2] += i[2]
                    temp_sig[3] = i[0]
                else:
                    candidate.append((temp_sig[0],
                                            temp_sig[1],
                                            read_name,
                                            temp_sig[2],
                                            svtype,
                                            Chr_name,
                                            hp_info))
                    temp_sig = i
                    temp_sig.append(i[0])
                while tot_i < len(Combine_sig_in_same_read_tot) and svtype != Combine_sig_in_same_read_tot[tot_i][2]:
                    tot_i += 1
            candidate.append((temp_sig[0],
                                    temp_sig[1],
                                    read_name,
                                    temp_sig[2],
                                    svtype,
                                    Chr_name,
                                    hp_info))
        else:
            temp_sig += [sum(sigs[0])]
            # merge_dis_bias = max([i[1]] for i in sigs)
            for i in sigs[1:]:
                tot_i += 1
                # if Combine_sig_in_same_read_tot[tot_i][2] == "DEL" and i[0] - temp_sig[2] <= max(i[1], temp_sig[1])+10:
                if Combine_sig_in_same_read_tot[tot_i][2] == "DEL" and i[0] - temp_sig[2] <= (merge_dis if merge_dis > 0 else min(temp_sig[1], i[1], 30)):
                    temp_sig[1] += i[1]
                    temp_sig[2] = sum(i)
                else:
                    candidate.append((temp_sig[0],
                                                        temp_sig[1],
                                                        read_name,
                                                        svtype,
                                                        Chr_name,
                                                        hp_info))
                    temp_sig = i
                    temp_sig.append(i[0] + i[1])
                while tot_i < len(Combine_sig_in_same_read_tot) and svtype != Combine_sig_in_same_read_tot[tot_i][2]:
                    tot_i += 1
            candidate.append((temp_sig[0],
                                                temp_sig[1],
                                                read_name,
                                                svtype,
                                                Chr_name,
                                                hp_info))

def parse_read(read, candidate, Chr_name, SV_size, min_mapq, max_split_parts, min_read_len, min_siglength, merge_del_threshold, merge_ins_threshold, MaxSize, hp_info):
    if read.query_length < min_read_len:
        return []
    Combine_sig_in_same_read_ins = list()
    Combine_sig_in_same_read_del = list()
    Combine_sig_in_same_read_tot = list()

    #new start
    process_signal = detect_flag(read.flag)

    if read.mapq >= min_mapq:
        pos_start = read.reference_start # 0-based
        pos_end = read.reference_end
        sig_start=pos_start
        softclip_left = 0
        softclip_right = 0
        hardclip_left = 0
        hardclip_right = 0
        if read.cigar[0][0] == 4:
            softclip_left = read.cigar[0][1]
        elif read.cigar[0][0] == 5:
            hardclip_left = read.cigar[0][1]

        pre_mal(read,Combine_sig_in_same_read_ins,Combine_sig_in_same_read_del, Combine_sig_in_same_read_tot, sig_start, min_siglength, -hardclip_left)

        if read.cigar[-1][0] == 4:
            softclip_right = read.cigar[-1][1]
        elif read.cigar[-1][0] == 5:
            hardclip_right = read.cigar[-1][1]

        if hardclip_left != 0:
            softclip_left = hardclip_left
        if hardclip_right != 0:
            softclip_right = hardclip_right

    # ************Combine signals in same read********************
    generate_combine_sigs(Combine_sig_in_same_read_ins, Chr_name, read.query_name, "INS", candidate["INS"], merge_ins_threshold, hp_info, Combine_sig_in_same_read_tot)
    generate_combine_sigs(Combine_sig_in_same_read_del, Chr_name, read.query_name, "DEL", candidate["DEL"], merge_del_threshold, hp_info, Combine_sig_in_same_read_tot)

    Supplementary_info = []
    if process_signal in [1,2]: # 0 / 16
        Tags = read.get_tags()
        if read.mapq >= min_mapq:
            if process_signal == 1:
                primary_info = [softclip_left, read.query_length-softclip_right, pos_start,
                pos_end, Chr_name, dic_starnd[process_signal]]
            else:
                primary_info = [softclip_right, read.query_length-softclip_left, pos_start,
                pos_end, Chr_name, dic_starnd[process_signal]]
        else:
            primary_info = []

        for i in Tags:
            if i[0] == 'SA':
                if process_signal == 1:
                    query_seq = read.query_sequence
                else:
                    query_seq = str(Seq(read.query_sequence).reverse_complement())
                Supplementary_info = i[1].split(';')[:-1]
                if len(Supplementary_info) > 0:
                    organize_split_signal(primary_info, Supplementary_info, read.query_length,
                        SV_size, min_mapq, max_split_parts, read.query_name, candidate, MaxSize, query_seq, hp_info)

        if len(Supplementary_info) == 0 and read.mapq >= min_mapq:
            candidate["CLIP"].append((read.query_name,
                                        0,
                                        read.reference_start,
                                        Chr_name,
                                        hp_info))
            candidate["CLIP"].append((read.query_name,
                                        1,
                                        read.reference_end,
                                        Chr_name,
                                        hp_info))
    return candidate

SVTYPES=["DEL", "INS", "DUP", "INV", "TRA"]
samfile=None
def single_pipe(sam_path, min_length, min_mapq, max_split_parts, min_read_len, temp_dir,
                task, min_siglength, merge_del_threshold, merge_ins_threshold, MaxSize, bed_regions):
    candidate = {}
    candidate["DEL"]=list()
    candidate["INS"]=list()
    candidate["DUP"]=list()
    candidate["INV"]=list()
    candidate["TRA"]=list()
    candidate["CLIP"]=list()
    reads_info_list= list()
    Chr_name = task[0]

    global samfile

    for read in samfile.fetch(Chr_name, task[1], task[2]):
        # handle_read(read, task[1], bed_regions, candidate, reads_info_list, Chr_name, min_length, min_mapq, max_split_parts, min_read_len, min_siglength, merge_del_threshold, merge_ins_threshold, MaxSize)
        if read.flag == 256 or read.flag == 272:
            continue
        pos_start = read.reference_start # 0-based
        pos_end = read.reference_end
        hp_info = 0
        Tags = read.get_tags()
        for i in Tags:
            if i[0] == 'HP':
                hp_info = i[1]
                # hp_info = 0
        in_bed = False
        if bed_regions != None:
            for bed_region in bed_regions:
                if pos_end <= bed_region[0] or pos_start >= bed_region[1]:
                    continue
                else:
                    in_bed = True
                    break
        else:
            in_bed = True
        if read.reference_start >= task[1] and in_bed:
            parse_read(read, candidate, Chr_name, min_length, min_mapq, max_split_parts,
                                min_read_len, min_siglength, merge_del_threshold,
                                merge_ins_threshold, MaxSize, hp_info)
            if read.mapq >= min_mapq:
                is_primary = 1 if read.flag in [0, 16] else 0
                reads_info_list.append((pos_start, pos_end, is_primary, read.query_name, Chr_name, hp_info))
    pid=current_process().pid
    for sv_type in SVTYPES:
        with open("%ssignatures/%s%s.pickle"%(temp_dir,pid,sv_type),"ab") as f:
            pickle.dump(candidate[sv_type],f)
    with open("%ssignatures/%sclip.pickle"%(temp_dir,pid),"ab") as f:
        pickle.dump(candidate["CLIP"],f)
    with open("%ssignatures/%sreads.pickle"%(temp_dir,pid),"ab") as f:
        pickle.dump(reads_info_list,f)
    logging.info("Finished %s:%d-%d."%(Chr_name, task[1], task[2]))
    gc.collect()
    # return (candidate, reads_info_list)
    return None

def process_process_sigs_type(args):
    sv_type, temporary_dir, pids, write_old_sigs=args
    #read
    type_candidates=[]
    for pid in pids:
        with open("%ssignatures/%s%s.pickle"%(temporary_dir,pid,sv_type), "rb") as f:
            while True:
                try:
                    candidate=pickle.load(f)
                    type_candidates.extend(candidate)
                except EOFError:
                    break
    #write
    # candidate["DEL"]: (start, length, read_name, "DEL", chrom, hp_info))
    if sv_type=="DEL":
        type_candidates.sort(key=lambda x: (x[4], x[0], x[1], x[2]))
        type_candidates=remove_duplicates_sorted(type_candidates)
        if write_old_sigs:
            with open("%s/DEL.sigs"%(temporary_dir),"w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%s\t%d\t%d\t%s\t%d\n"%(ele[3], ele[4], ele[0], ele[1], ele[2], ele[5])
                        print(line, end="",file=f)

    # candidate["INS"]: (start, delta_length, read_name, ins_sequence, "INS", chrom, hp_info))
    elif sv_type=="INS":
        type_candidates.sort(key=lambda x: (x[5], x[0], x[1], x[2], x[3]))
        type_candidates=remove_duplicates_sorted(type_candidates)
        if write_old_sigs:
            with open("%s/INS.sigs"%(temporary_dir),"w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%s\t%d\t%d\t%s\t%s\t%d\n"%(ele[4], ele[5], ele[0], ele[1], ele[2], ele[3], ele[6])
                        print(line, end="",file=f)

    # candidate["DUP"]: (start, end, read_name, "DUP", chrom, hp_info))
    elif sv_type=="DUP":
        type_candidates.sort(key=lambda x: (x[4], x[0], x[1], x[2]))
        type_candidates=remove_duplicates_sorted(type_candidates)
        if write_old_sigs:
            with open("%s/DUP.sigs"%(temporary_dir),"w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%s\t%d\t%d\t%s\t%d\n"%(ele[-3], ele[-2], ele[0], ele[1], ele[2], ele[-1])
                        print(line, end="",file=f)

    # candidate["INV"]: (strand, start, end, read_name, "INV", chrom, hp_info))
    elif sv_type=="INV":
        type_candidates.sort(key=lambda x: (x[5], x[1], x[2], x[0], x[3])) # x[5], x[0], x[1], x[2], x[3]
        type_candidates=remove_duplicates_sorted(type_candidates)
        if write_old_sigs:
            with open("%s/INV.sigs"%(temporary_dir),"w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%s\t%s\t%d\t%d\t%s\t%d\n"%(ele[4], ele[5], ele[0], ele[1], ele[2], ele[3], ele[6])
                        print(line, end="",file=f)

    # candidate["TRA"]: (type, pos1, chrom2, pos2, read_name, "TRA", chrom, hp_info))
    elif sv_type=="TRA":
        type_candidates.sort(key=lambda x: (x[6], x[2], x[0], x[1], x[3], x[4]))
        type_candidates=remove_duplicates_sorted(type_candidates)
        if write_old_sigs:
            with open("%s/TRA.sigs"%(temporary_dir),"w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%s\t%s\t%d\t%s\t%d\t%s\t%d\n"%(ele[-3], ele[-2], ele[0], ele[1], ele[2], ele[3], ele[4], ele[-1])
                        print(line, end="",file=f)
    # (pos_start, pos_end, is_primary, read.query_name, Chr_name, hp_info)
    elif sv_type=="reads":
        type_candidates.sort(key=lambda x: (x[4]))#reads file not deduped, might be resolved later
        if write_old_sigs:
            with open("%s/reads.sigs"%(temporary_dir), "w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%d\t%d\t%d\t%s\t%d\n"%(ele[4], ele[0], ele[1], ele[2], ele[3], ele[5])
                        print(line,end="",file=f)

    # (read_name, 0/1, pos, chrom, hp_info)
    elif sv_type=="clip":
        type_candidates.sort(key=lambda x: (x[3], x[2], x[0]))#reads file not deduped, might be resolved later
        if write_old_sigs:
            with open("%s/clip.sigs"%(temporary_dir), "w") as f:
                if len(type_candidates)!=0:
                    for ele in type_candidates:
                        line="%s\t%d\t%d\t%s\t%d\n"%(ele[3], ele[2], ele[1], ele[0], ele[4])
                        print(line,end="",file=f)
    index={}
    reads_count={}
    with open("%s/%s.pickle"%(temporary_dir,sv_type),"wb") as f:
        chr=None
        startl=0
        start=0
        if sv_type=="reads":
            if len(type_candidates)!=0:
                for i in range(len(type_candidates)):
                    ele=type_candidates[i]
                    if ele[-2]!=chr:
                        if chr==None:
                            chr=ele[-2]
                        else:
                            dump=pickle.dumps(type_candidates[startl:i])
                            f.write(dump)
                            index[chr]=start
                            reads_count[chr]=i-startl
                            start+=len(dump)
                            chr=ele[-2]
                            startl=i
                pickle.dump(type_candidates[startl:],f)
                index[chr]=start
                reads_count[chr]=len(type_candidates)-startl
        else:
            if len(type_candidates)!=0:
                for i in range(len(type_candidates)):
                    ele=type_candidates[i]
                    if ele[-2]!=chr:
                        if chr==None:
                            chr=ele[-2]
                        else:
                            dump=pickle.dumps(type_candidates[startl:i])
                            f.write(dump)
                            index[chr]=start
                            start+=len(dump)
                            chr=ele[-2]
                            startl=i
                pickle.dump(type_candidates[startl:],f)
                index[chr]=start
    return (sv_type,index,reads_count)

def remove_duplicates_sorted(sorted):
    if len(sorted) == 0:
        return []
    i=0
    j=0
    while i < len(sorted):
        if sorted[i] != sorted[j]:
            j += 1
            sorted[j] = sorted[i]
        i += 1

    return sorted[:j+1]
