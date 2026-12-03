#!/bin/bash --login

RAW_DIR=../data/raw_reads
REF_DIR=../data/ref
OUT_DIR=../data/read_alignments

# Experiment 1
for i in $RAW_DIR/2024_11_08_linear_amps_lettuce/*.fastq
do
  minimap2 -x map-ont $REF_DIR/Isolates_panel1_MS01_full_len.fna \
    $i -N 5 -o $OUT_DIR/2024_11_08_aln_lettuce/$(basename $i).paf
done

#Experiment 2
for i in $RAW_DIR/2025_02_24_linear_amps_lettuce/*.fastq
do
  minimap2 -x map-ont $REF_DIR/Isolates_panel1_MS01_full_len.fna \
    $i -N 5 -o $OUT_DIR/2025_02_24_aln_lettuce/$(basename $i).paf
done
