#!/usr/bin/env python

import random, json, argparse
import numpy as np
import Bio.SeqIO as SeqIO
from Bio.Seq import Seq
'''
cat ../../MS01_chromatograms/*.fasta > all_MS01_seqs.fasta
mafft --6merpair --addfragments all_MS01_seqs.fasta EXF_150_MS01_ref.fna > mafft.out
blastn -query all_MS01_seqs.fasta -db EXF_150_MS01_ref.fna -outfmt 3 -line_length 500  > blast.out
python variants_from_alignments.py
'''  

def seqs_from_blast(blast_file):
    '''
    Takes a file produced from a blastn command like below (assuming entire hit on one line) and 
    outputs a dictionary with the query as the key and a dictionary with the following keys: subject, qstart, qstop, sstart, sstop, qseq, sseq
    blastn -query all_MS01_seqs.fasta -db EXF_150_MS01_ref.fna -outfmt 3 -line_length 500  > blast.out
    '''
    query, subj, qseq, sseq = "", "", "", ""
    qstart, qstop, sstart, sstop = 0, 0, 0, 0
    seq_dict = {}
    with open(blast_file, "r") as ifile:
        line = ifile.readline()
        while line != "":
            if "Query= " in line:
                query = line.strip().split("= ")[1]
                while "Sequences producing significant alignments" not in line:
                    line = ifile.readline()
                line = ifile.readline() # Blank line
                line = ifile.readline() # First hit
                subj = line.split()[0]
            elif "Query_" in line:
                spl = line.split()
                qstart, qstop, qseq = int(spl[1]), int(spl[3]), spl[2]
                line = ifile.readline()
                spl = line.split()
                sstart, sstop, sseq = int(spl[1]), int(spl[3]), spl[2]
                seq_dict[query] = {"subj": subj, "qstart": qstart, "qstop": qstop, "sstart": sstart, "sstop": sstop, "qseq": qseq, "sseq": sseq}
            line = ifile.readline()
    return(seq_dict)

def convert_aln_to_blastn3(qseq, sseq):
    new_qseq, new_sseq = "", ""
    # print(sseq)
    # print(qseq)
    for q, s in zip(qseq, sseq):
        if (q == s) and (q != "-"):
            new_qseq += q
            new_sseq += "."
        elif (q != s):
            new_qseq += q
            new_sseq += s
        
    rev_q = new_qseq[::-1]
    rev_s = new_sseq[::-1]
    # print(new_qseq)
    # print(new_sseq)
    qstart = 1
    while new_sseq[qstart-1] == "-":
        qstart += 1
    sstart = 1
    while new_qseq[sstart-1] == "-":
        sstart += 1
    qgap_at_end = 0
    while rev_q[qgap_at_end] == "-":
        qgap_at_end += 1
    sstop = len(new_qseq) - new_sseq.count("-") - qgap_at_end
    qstop = len(new_sseq) - new_qseq.count("-")
    end_trim = len(new_sseq) - qgap_at_end
    return(new_qseq[sstart-1:end_trim], new_sseq[sstart-1:end_trim], qstart, sstart, qstop, sstop)
    
    
    
def seqs_from_mafft(mafft_file, min_len = 200):
    '''
    mafft --6merpair --addfragments all_MS01_seqs.fasta EXF_150_MS01_ref.fna > mafft.out
    '''
    query, subj, qseq, sseq = "", "", "", ""
    qstart, qstop, sstart, sstop = 0, 0, 0, 0
    seq_count = 0
    seq_dict = {}
    with open(mafft_file, "r") as ifile:
        line = ifile.readline()
        # seq = ""
        while line != "":
            if line[0] == ">":
                query = line[1:].strip()
                seq_count += 1
                seq_dict[query] = {"qseq" : ""}
                if seq_count == 1:
                    subj = query
            else:
                seq_dict[query]["qseq"] += line.strip().upper()
            line = ifile.readline()
    sseq = seq_dict[subj]["qseq"]
    for i in list(seq_dict.keys()):
        if (len(seq_dict[i]["qseq"]) - seq_dict[i]["qseq"].count("-")) < min_len:
            del seq_dict[i]
    if sseq[0] == "-":
        raise ValueError("The reference sequence should extend beyond the aligned sequences.\nRealign to a longer reference or retrim by quality.")
    else:
        for i in seq_dict:
            seq_dict[i]["sseq"] = sseq
            seq_dict[i]["subj"] = subj
    return(seq_dict)

def get_call_qualities(in_file, q_thresh=20):
    in_data = SeqIO.read(in_file, 'abi')
    seq_str, quals = in_data.seq, in_data.letter_annotations["phred_quality"]
    blanked_seq = "".join([seq_str[i] if quals[i] >= q_thresh else " " for i in range(len(seq_str))])
    seq_list = blanked_seq.split()
    longest_seq_len = 0
    for i in seq_list:
        if len(i) > longest_seq_len:
            longest_seq_len = len(i)
    for i in seq_list:
        if len(i) == longest_seq_len:
            cut_seq = i
            break
    start = seq_str.find(cut_seq)
    stop = start + longest_seq_len
    return(quals[start:stop])

def match_quals_to_aln_seq(qseq, quals, qstart, qstop):
    quals_out = quals.copy()[qstart-1:qstop]
    count_inserts = 0
    for i in range(len(qseq)):
        if qseq[i] == "-":
            quals_out.insert(i + count_inserts, "0")
            #count_inserts += 1
    return(quals_out)
    
def find_repeats(seq, monomers, min_reps = 2):
    index = np.arange(0, len(seq), 1)
    seq_arr = np.array(list(seq))
    non_gap_seq = "".join(seq_arr[seq_arr != "-"])
    non_gap_index = index[seq_arr != "-"]
    seq_len = len(non_gap_seq)
    res_dict = {}
    for pattern in monomers:
        res_dict[pattern] = {}
        k = len(pattern)
        res_dict[pattern]["sum"] = np.zeros(seq_len)
        for frame in range(k): # assuming that the repeat can be in any frame, but not rc
            motif = pattern[frame:] + pattern[:frame]
            motif_res = np.array([(non_gap_seq[pos:pos+k] == motif) for pos in range(seq_len)])
            res_dict[pattern]["sum"] += motif_res
        running_sum = 0
        running_pos = []
        n_rep_regions = 0
        res_dict[pattern]["rep_found"] = np.zeros(seq_len)
        for i in range(seq_len):
            if res_dict[pattern]["sum"][i] == 0:
                if running_sum > ((min_reps-1)*k):
                    n_rep_regions += 1
                    res_dict[pattern]["rep_found"][running_pos] = 1
                    res_dict[pattern]["rep_found"][running_pos[-1]:running_pos[-1]+k] = 1
                running_sum = 0
                running_pos = []
            else:
                running_sum += res_dict[pattern]["sum"][i]
                running_pos.append(i)
        if running_sum > ((min_reps-1)*k):
            n_rep_regions += 1
            res_dict[pattern]["rep_found"][running_pos] = 1
        res_dict[pattern]["rep_indicies"] = non_gap_index[res_dict[pattern]["rep_found"] == 1]
        res_dict[pattern]["repeat_len_nucs"] = len(res_dict[pattern]["rep_indicies"])
        res_dict[pattern]["repeat_count"] = res_dict[pattern]["repeat_len_nucs"]/k
        res_dict[pattern]["n_repetitive_regions"] = n_rep_regions
        if res_dict[pattern]["repeat_count"] >= min_reps:
            min_ind = np.min(res_dict[pattern]["rep_indicies"])
            max_ind = np.max(res_dict[pattern]["rep_indicies"])
            res_dict[pattern]["pre-rep_seq"] = "".join(seq_arr[index < min_ind])
            res_dict[pattern]["post-rep_seq"] = "".join(seq_arr[index > max_ind])
            res_dict[pattern]["rep_seq"] = "".join(seq_arr[np.logical_and((min_ind < index), (index < max_ind))])
        else:
            res_dict[pattern]["pre-rep_seq"] = ""
            res_dict[pattern]["post-rep_seq"] = ""
            res_dict[pattern]["rep_seq"] = ""
    return(res_dict) 
        
def remove_gaps_at_ends(seq, side_to_remove):
    seq_arr = np.array(list(seq))
    non_gaps = np.where(seq_arr != "-")
    if non_gaps[0].shape[0] == 0:
        return("")
    else:
        if side_to_remove == "5'":
            return(seq[np.min(non_gaps):])
        elif side_to_remove == "3'":
            return(seq[:np.max(non_gaps)+1])
        elif side_to_remove == "both":
            return(seq[np.min(non_gaps):np.max(non_gaps)+1])
        else:
            raise ValueError("Please specify \"5'\", \"3'\", or \"both\" as the side from which to remove gaps.")
    
def correct_ms_alignments(seq_dict, monomers=["TCA"], dir = "left"):
    subj = ""
    for query in seq_dict:
        res = find_repeats(seq_dict[query]["qseq"], monomers, min_reps = 3)
        seq_dict[query]["pre-rep"] = remove_gaps_at_ends(res[monomers[0]]["pre-rep_seq"], "3'")
        seq_dict[query]["post-rep"] = remove_gaps_at_ends(res[monomers[0]]["post-rep_seq"], "5'")
        seq_dict[query]["rep"] = remove_gaps_at_ends(res[monomers[0]]["rep_seq"], "both")
        subj = seq_dict[query]["subj"]
    max_pre = max([len(seq_dict[x]["pre-rep"]) for x in seq_dict])
    max_post = max([len(seq_dict[x]["post-rep"]) for x in seq_dict])
    max_rep = max([len(seq_dict[x]["rep"]) for x in seq_dict])
    for query in seq_dict:
        out = seq_dict[query]["pre-rep"] + "-"*(max_pre - len(seq_dict[query]["pre-rep"]))
        rep_gaps_n = seq_dict[query]["rep"].count("-")
        rep_no_gaps = "".join([x for x in seq_dict[query]["rep"] if x != "-"])
        out += rep_no_gaps + "-"*(max_rep - len(rep_no_gaps))
        out += "-"*(max_post - len(seq_dict[query]["post-rep"])) + seq_dict[query]["post-rep"]      
        seq_dict[query]["qseq"] = out
    for query in seq_dict:
        seq_dict[query]["sseq"] = seq_dict[subj]["qseq"]
    del seq_dict[subj]
    

def format_polymorphisms(subj, query, qseq, sseq, quals, sstart):
    buffer = ""
    variants = set()
    res_dict = {}
    current_ins_len = 0
    current_del_len = 0
    for i in range(len(sseq)):
        if sseq[i] != ".":
            if qseq[i] == "-":
                if current_del_len > 0:
                    res_dict[i-current_del_len-1]["ref"] += sseq[i]
                else:
                    res_dict[i-1] = {"type" : "del", "ref": qseq[i-1] + sseq[i], "alt": qseq[i-1], "qual": quals[i]}
                current_del_len += 1
                current_ins_len = 0
            elif sseq[i] == "-":
                if current_ins_len > 0:
                    res_dict[i-current_ins_len-1]["alt"] += qseq[i] # need to make sure the indexes are right
                    res_dict[i-current_ins_len-1]["qual"] += quals[i]
                else:
                    if sseq[i-1] == ".":
                        ref = qseq[i-1]
                    else:
                        ref = sseq[i-1]
                    res_dict[i-1] = {"type" : "ins", "ref": ref, "alt": qseq[i-1] + qseq[i], "qual": quals[i]}
                current_ins_len += 1
                current_del_len = 0
            else:
                res_dict[i] = {"type" : "snp", "ref": sseq[i], "alt": qseq[i], "qual": quals[i]}
                current_ins_len = 0
                current_del_len = 0
        else:
            current_ins_len = 0
            current_del_len = 0
    var_pos = list(res_dict.keys())
    var_pos.sort()
    ins_count = 0
    for i in var_pos:
        type, ref, alt, qual = [res_dict[i][x] for x in ["type", "ref", "alt", "qual"]]
        pos = sstart + i - ins_count
        if type == "ins":
            ins_count += len(alt)
        id = "."
        buffer += F"{subj}\t{pos}\t{id}\t{ref}\t{alt}\t{qual}\t{query}\t{type}\n"
        variants.add(F"{pos}\t{ref}\t{alt}\t{type}")
    return(buffer, variants)
                
def variant_matrix_row(var, var_id, loc_dict, sample_id_dict):
    sample_list = list(sample_id_dict.keys())
    res = ["0"]*len(sample_list)
    pos = int(var.split("\t")[0])
    for i, sample in enumerate(sample_list):
        if (pos < loc_dict[sample]["sstart"]) or (pos > loc_dict[sample]["sstop"]):
            res[i] = ""
        elif var_id in sample_id_dict[sample]:
            res[i] = "1"
    return(F"{var_id},{','.join(res)}\n")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, default = "mafft.out", help="MAFFT alignment")
    parser.add_argument("-o", "--output", type=str, help="output prefix")
    parser.add_argument("-q", "--quals", type=str, default="", help="path to chromatograms for qualities")
    parser.add_argument("-r", "--repeats", type=str, default="", help="If repeats should be present, then provide a single monomer or a comma-separated list (i.e. \"TCA,AAG\")")
    args = parser.parse_args()
    header = "CHROM\tPOS\tID\tREF\tALT\tQUAL\tsample\tvariant_type\n"
    buffer = ""
    loc_dict = {}
    var_set = set()
    count = 0   
    seq_dict = seqs_from_mafft(args.input)
    barcodes_before = set(seq_dict.keys())
    if args.repeats != "":
        correct_ms_alignments(seq_dict, monomers=args.repeats.split(","))
    for i in seq_dict:
        if count > 999:
            break
        else:
            count += 1
            print(i)
            if (args.repeats != "" and seq_dict[i]["rep"] != "") or args.repeats == "": # Only exclude if repeats are needed but not found
                qseq_trim, sseq_trim, qstart, sstart, qstop, sstop = convert_aln_to_blastn3(seq_dict[i]["qseq"], seq_dict[i]["sseq"])
                #print(F"sstart: {sstart}, sstop: {sstop}, qstart: {qstart}, qstop: {qstop}")
                subj =  seq_dict[i]["subj"]
                if args.quals != "":
                    quals = get_call_qualities(F"{args.quals}/{i}.ab1")
                    new_quals = match_quals_to_aln_seq(qseq_trim, quals, qstart, qstop)
                else:
                    new_quals = [0]*len(qseq_trim) # Set qualities to zero if not provided
                loc_dict[i] = {"qstart": qstart, "qstop": qstop, "sstart": sstart, "sstop": sstop}
                new_lines, variants = format_polymorphisms(subj, i, qseq_trim, sseq_trim, new_quals, sstart)
                buffer += new_lines
                var_set.update(variants)
            else:
                print(F"Seq excluded: {i}")
    id_buffer = "POS\tREF\tALT\tTYPE\tID\n"
    var_dict = {}
    for i in var_set:
        ID = '%06x' % random.randrange(16**8)
        id_buffer += i + F"\t{ID}\n"
        var_dict[i] = ID

    with open(F"{args.output}_unique_variant_IDs.json", "w") as ofile:
        json.dump(var_dict, ofile)
        
    with open(F"{args.output}_unique_variants.txt", "w") as ofile:
        ofile.write(id_buffer)   
        
    #"CHROM\tPOS\tID\tREF\tALT\tQUAL\tsample\tvariant_type\n"
    buffer_lines = buffer.strip().split("\n")
    vars_w_ids_buffer = header
    sample_id_dict = {}
    for i in buffer_lines:
        spl = i.split("\t")
        key = "\t".join([spl[1], spl[3], spl[4], spl[7]]) # Get the key from the pos, ref, alt, and type
        if spl[6] in sample_id_dict:
            sample_id_dict[spl[6]].add(var_dict[key])
        else:
            sample_id_dict[spl[6]] = set([var_dict[key]])
        spl[2] = var_dict[key]
        vars_w_ids_buffer += "\t".join(spl) + "\n"
        
    with open(F"{args.output}_variants.vcf", "w") as ofile:
        ofile.write(vars_w_ids_buffer)
        
    variant_matrix = "Var_id," + ",".join(list(sample_id_dict.keys())) + "\n"
    for var in var_dict:
        variant_matrix += variant_matrix_row(var, var_dict[var], loc_dict, sample_id_dict)

    with open(F"{args.output}_variant_matrix.csv", "w") as ofile:
        ofile.write(variant_matrix)

if __name__ == "__main__":
    main()