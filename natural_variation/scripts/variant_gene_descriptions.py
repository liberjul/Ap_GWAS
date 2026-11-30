#!/usr/bin/env python

import glob, json, argparse

'''
python ./variant_gene_descriptions.py \
  -v ../data/SNP_ids_20241220.txt \
  -g "../../Genome_seqs/AurpulNBB1.*.gff3" \
  -o ../data/variant_products.csv
'''

def build_gff_index(gff, n=1e5, index_dict={}):
    with open(gff, "r") as ifile:
        line = ifile.readline()
        while line != "":
            if line[0] != "#":
                spl = line.split("\t")
                if spl[2] == "gene":
                    chr, start, stop, descr = spl[0], int(spl[3]), int(spl[4]), spl[8]
                    product = [x.replace("product_name=", "") for x in descr.split(";") if "product_name" in x][0]
                    name = [x.replace("Name=", "") for x in descr.split(";") if "Name=" in x][0]
                    gene_info = [start, stop, name, product]
                    intv_1 = int(start - start%n)
                    intv_2 = int(stop - stop%n)
                    intv_3 = int(start - start%n - n/2)
                    intv_4 = int(stop - stop%n - n/2)
                    unique_intvs = list(set([intv_1, intv_2, intv_3, intv_4]))
                    for intv in unique_intvs:
                        key_i = F"{chr}|{intv}"
                        if key_i in index_dict:
                            index_dict[key_i].append(gene_info)
                        else:
                            index_dict[key_i] = [gene_info]
            line = ifile.readline()
    return(index_dict)
    
def get_products(index_dict, chr, pos, n=1e5, closest=False):
    prod_list = []
    if pos%n >= n/4 and pos%n < 3*n/4:
        intv = int(pos-pos%n)
    elif pos%n < n/4:
        intv = int(pos-pos%n - n/2)
    else:
        intv = int(pos-pos%n + n/2)
    if intv < 0:
        intv = 0
    elif F"{chr}|{intv}" not in index_dict:
        intv = int(pos-pos%n)
    if F"{chr}|{intv}" not in index_dict:
        return(prod_list)
    gene_list = index_dict[F"{chr}|{intv}"] # all genes in n chunk
    if not closest:
        for gene in gene_list:
            if pos >= gene[0] and pos <= gene[1]: # greater than start, less than stop
                prod_list.append(F"{gene[2]}={gene[3]}")
    else:
        min_dist = n
        for gene in gene_list: # find min distance first
            if abs(pos - gene[0]) < min_dist: # distance to start less than current minimum
                min_dist = abs(pos - gene[0])
            elif abs(pos - gene[1]) < min_dist: # distance to stop less than current minimum
                min_dist = abs(pos - gene[1])
        for gene in gene_list: # get info from the minimum distance
            if abs(pos - gene[0]) == min_dist or abs(pos - gene[1]) == min_dist:
                prod_list.append(F"{gene[2]}={gene[3]}")
            
    return(prod_list)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-v", "--vars", type=str, help="VCF of variants, or names (\"<chr>_<pos>_...\") as the first column of a TSV file")
    parser.add_argument("-g", "--gff", type=str, help="GFF file(s)")
    parser.add_argument("-o", "--out", type=str, help="output path for a tab-delimited file of product descriptions")
    args = parser.parse_args()
    gffs = glob.glob(args.gff)
    index_dict = {}
    for gff in gffs:
        index_dict = build_gff_index(gff, index_dict=index_dict)
    print(index_dict)
    with open(args.vars, "r") as vfile, open(args.out, "w") as ofile:
        buffer = "Var_ID,products_within,products_closest\n"
        count = 0
        line = vfile.readline()
        if args.vars.split(".")[-1] == "vcf":
            while line != "" and line[0] == "#":
                line = ifile.readline()
            while line != "":
                pass # This needs to still be written
                line = ifile.readline()
        else:
            line = vfile.readline()
            while line != "":
                count += 1
                name = line.split()[0]
                # print(name)
                spl = name.split("_")
                pref, chr, pos = spl[0:3]
                chr = F"{pref}_{chr}"
                gene_info1 = ";".join(get_products(index_dict, chr, int(pos)))
                gene_info2 = ";".join(get_products(index_dict, chr, int(pos), closest=True))
                buffer = F"{buffer}{name},{gene_info1},{gene_info2}\n"
                if count % 1e4 == 0:
                    print(F"{count} variants processed...")
                    ofile.write(buffer)
                    buffer = ""
                line = vfile.readline()
            print(F"{count} variants processed...")
            ofile.write(buffer)
            buffer = ""
            

if __name__ == "__main__":
    main()