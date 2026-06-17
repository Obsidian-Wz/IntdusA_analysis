#!/usr/bin/env bash

# ==============================================================================
# Pipeline: Sequence Extraction, Alignment, BLAST Screening & GFF Intersection
# Author: Zhao Wang
# ==============================================================================

set -e # Terminate script immediately on individual step failure

# Establish output structures
mkdir -p ./results/BLAST_5kb

echo "=== [Stage 1] Initializing structural coordinate profiles via R ==="
Rscript ./identify_attL_islands.R

echo "=== [Stage 2] Parsing attR segments and launching MAFFT alignment ==="
dos2unix -q ./results/attR_regions.bed
awk '$6 == "+" {print}' ./results/attR_regions.bed > ./results/attR_regions_pos.bed
awk '$6 == "-" {print}' ./results/attR_regions.bed > ./results/attR_regions_neg.bed

seqtk subseq ./data/nucl.fasta ./results/attR_regions_pos.bed > ./results/attR_pos.fa
seqtk subseq ./data/nucl.fasta ./results/attR_regions_neg.bed | seqtk seq -r > ./results/attR_neg.fa
cat ./results/attR_pos.fa ./results/attR_neg.fa > ./results/attR_region.fa

# Compute length matrix and execute global alignment
seqkit fx2tab -l -n ./results/attR_region.fa > ./results/attR_lengths.txt
mafft --maxiterate 1000 --globalpair ./results/attR_region.fa > ./results/attR_region.aln.fa

echo "=== Extracting Core 22bp attR Query Motifs ==="
# ------------------------------------------------------------------------------
# ACADEMIC LOGISTICAL NOTICE (Jalview vs Automated Curation):
# In standard production/publication pipelines, it is highly recommended to 
# import './results/attR_region.aln.fa' into Jalview (or similar MSA viewers) 
# to manually inspect the alignment layout and visually trim the core attR region 
# (benchmarked at positions 139-160 relative to the NZ_CP110188.1 anchor locus).
#
# For the purpose of seamless repository orchestration and automated testing, 
# the downstream headless Bash command below replicates this trimming slice.
# ------------------------------------------------------------------------------

seqkit subseq -r 148:169 ./results/attR_region.aln.fa | \
awk '/^>/ {print; next} {gsub(/-/, ""); if($0!="") print}' > ./results/attR_22bp.fasta

echo "Successfully compiled core queries -> ./results/attR_22bp.fasta"

echo "=== [Stage 3] Processing 100kb scanning fields and executing BLASTn ==="
dos2unix -q ./results/dusA_downstream_100kb.bed
awk '$6 == "+" {print}' ./results/dusA_downstream_100kb.bed > ./results/downstream_regions_pos.bed
awk '$6 == "-" {print}' ./results/dusA_downstream_100kb.bed > ./results/downstream_regions_neg.bed

seqtk subseq ./data/nucl.fasta ./results/downstream_regions_pos.bed > ./results/downstream_pos.fa
seqtk subseq ./data/nucl.fasta ./results/downstream_regions_neg.bed | seqtk seq -r > ./results/downstream_neg.fa
cat ./results/downstream_pos.fa ./results/downstream_neg.fa > ./results/downstream_region.fa

# Blast DB indexing and short-read homology exploration
makeblastdb -in ./results/downstream_region.fa -dbtype nucl -out ./results/BLAST_5kb/downstream_db
blastn -query ./results/attR_22bp.fasta -db ./results/BLAST_5kb/downstream_db -task blastn-short -word_size 10 \
       -num_threads 6 -outfmt 6 -out ./results/blast_results.txt

echo "=== Workflow executed successfully. Proceed to R downstream metrics parsing. ==="
Rscript ./identify_attL_islands.R