#!/usr/bin/env bash
# Raw-read WGBS demo: one calf (high BHB, calf 2258, SRR14695690), 2 M read pairs, BTA19 only
set -euo pipefail
fastq-dump -X 2000000 --split-files --gzip -O data/raw SRR14695690
trim_galore --paired --cores 2 --fastqc --fastqc_args "-o results/qc" -o data/trimmed \
  data/raw/SRR14695690_1.fastq.gz data/raw/SRR14695690_2.fastq.gz
F=Bos_taurus.ARS-UCD1.2.dna.primary_assembly.19.fa.gz
wget -P reference/bta19 https://ftp.ensembl.org/pub/release-110/fasta/bos_taurus/dna/$F
gunzip reference/bta19/$F
bismark_genome_preparation --parallel 2 reference/bta19/
bismark --genome reference/bta19/ -1 data/trimmed/SRR14695690_1_val_1.fq.gz \
  -2 data/trimmed/SRR14695690_2_val_2.fq.gz -o results/bismark --basename high_2258
deduplicate_bismark --paired --output_dir results/bismark results/bismark/high_2258_pe.bam
bismark_methylation_extractor --paired-end --no_overlap --comprehensive --gzip --bedGraph \
  -o results/methylation results/bismark/high_2258_pe.deduplicated.bam
cd results/bismark && bismark2report
