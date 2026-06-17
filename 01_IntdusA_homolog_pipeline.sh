#!/bin/bash

# =========================================================
# Pipeline: IntdusA homolog analysis
# Author: Zhao Wang
# =========================================================

set -euo pipefail

THREADS=8
DATA_DIR="data"
RESULTS_DIR="results"
mkdir -p "$DATA_DIR" "$RESULTS_DIR"

############################################
# Step 1: Download assembly metadata
############################################
download_metadata() {
    echo "[1] Download assembly summary"
    wget -q https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt \
        -O $DATA_DIR/assembly_summary_refseq.txt
}

############################################
# Step 2: Download GFF annotation files
############################################
download_gff() {
    echo "[3] Download GFF files"

    mkdir -p "$DATA_DIR/gff"

    while read -r gcf; do
        ftp_path=$(awk -v id="$gcf" -F "\t" '$1 == id {print $20}' \
            $DATA_DIR/assembly_summary_refseq.txt)

        [[ -z "$ftp_path" ]] && continue

        asm=$(basename "$ftp_path")
        gff_file="${asm}_genomic.gff.gz"

        mkdir -p "$DATA_DIR/gff/$gcf"

        curl -L \
            -o "$DATA_DIR/gff/$gcf/genomic.gff.gz" \
            "${ftp_path}/${gff_file}"

        gunzip -f "$DATA_DIR/gff/$gcf/genomic.gff.gz"
    done < $DATA_DIR/gcf_ids_example.txt
}

############################################
# Step 3: Download protein FASTA
############################################
download_proteins() {
    echo "[2] Download protein FASTA"
    mkdir -p $RESULTS_DIR/protein_faa

    while read -r gcf; do
        ftp_path=$(awk -v id="$gcf" -F "\t" '$1 == id {print $20}' $DATA_DIR/assembly_summary_refseq.txt)
        [[ -z "$ftp_path" ]] && continue

        asm=$(basename "$ftp_path")
        file="${asm}_protein.faa.gz"

        curl -L -o "$RESULTS_DIR/protein_faa/$file" "${ftp_path}/${file}"
    done < $DATA_DIR/gcf_ids_example.txt
}

############################################
# Step 4: Merge FASTA
############################################
merge_fasta() {
    echo "[4] Merge FASTA"
    zcat $RESULTS_DIR/protein_faa/*.gz > $RESULTS_DIR/all_proteins.faa
}

############################################
# Step 5: BLAST search
############################################
run_blast() {
    echo "[5] BLAST search"

    makeblastdb -in $RESULTS_DIR/all_proteins.faa -dbtype prot -out $RESULTS_DIR/db

    blastp \
      -query $DATA_DIR/Int.fasta \
      -db $RESULTS_DIR/db \
      -evalue 1e-10 \
      -outfmt "6 qseqid sseqid pident length mismatch gapopen qlen slen evalue bitscore" \
      -num_threads $THREADS \
      -max_target_seqs 10000 \
      -out $RESULTS_DIR/blast.tsv
}

############################################
# Step 6: Extract integrase IDs
############################################
extract_integrase_ids() {
    echo "[6] Extract integrase IDs"

    awk '$9 <= 1e-10 && ($4/$7) >= 0.8 {print $2}' \
        $RESULTS_DIR/blast.tsv \
        | sort | uniq > $RESULTS_DIR/integrase_ids.txt

    wc -l $RESULTS_DIR/integrase_ids.txt
}

############################################
# Step 7: Extract genomic features
############################################
extract_features() {
    echo "[7] Extract genomic features"

    out_file="$RESULTS_DIR/genomic_features.gff3"
    > "$out_file"

    for gff in "$DATA_DIR"/gff/GCF_*/genomic.gff; do
        if [[ -f "$gff" ]]; then
            echo "Processing $gff ..."
            grep -P "\t(CDS|tRNA)\t" "$gff" >> "$out_file"
        else
            echo "Skipping $gff: not found"
        fi
    done
}

############################################
# Step 8: Extract upstream genes
############################################
extract_upstream() {
    echo "[8] Extract genomic context"

    awk -F'\t' '
    BEGIN {
        while ((getline id < "'$RESULTS_DIR'/integrase_ids.txt") > 0) {
            ids[id]=1
        }
    }
    {
        lines[NR]=$0
    }
    END {
        for(i=1;i<=NR;i++){
            match(lines[i], /protein_id=([^;]+)/, m)
            if(m[1] && (m[1] in ids)){
                print lines[i]

                split(lines[i], f, "\t")
                strand=f[7]

                if(strand=="+" && i>1) print lines[i-1]
                if(strand=="-" && i<NR) print lines[i+1]
            }
        }
    }
    ' $RESULTS_DIR/genomic_features.gff3 > $RESULTS_DIR/upstream.gff3
}

############################################
# Step 9: Extract neighbor protein IDs
############################################
extract_neighbor_ids() {
    echo "[9] Extract neighbor IDs"

    grep -o 'protein_id=[^;]*' $RESULTS_DIR/upstream.gff3 \
        | sed 's/protein_id=//' \
        | grep -v -F -f $RESULTS_DIR/integrase_ids.txt \
        | sort -u \
        > $RESULTS_DIR/neighbor_ids.txt
}

############################################
# Step 10: Fetch neighbor protein sequences
############################################
fetch_neighbor_sequences() {
    echo "[10] Fetch neighbor proteins"

    cat $RESULTS_DIR/neighbor_ids.txt \
        | epost -db protein \
        | efetch -format fasta \
        > $RESULTS_DIR/Neighbor_Proteins.fasta
}

############################################
# Step 11: HMMER dusA identification
############################################
run_hmm() {
    echo "[11] HMMER dusA detection"

    mkdir -p $RESULTS_DIR/hmm

    hmmsearch --cpu 4 --cut_ga \
        --tblout $RESULTS_DIR/hmm/PF01207.tbl \
        $DATA_DIR/PF01207.hmm $RESULTS_DIR/Neighbor_Proteins.fasta

    hmmsearch --cpu 4 -E 1e-50 \
        --tblout $RESULTS_DIR/hmm/PRK11815.tbl \
        $DATA_DIR/PRK11815.hmm $RESULTS_DIR/Neighbor_Proteins.fasta

    grep -v '^#' $RESULTS_DIR/hmm/PF01207.tbl | awk '{print $1}' > $RESULTS_DIR/dusA_pf.txt
    grep -v '^#' $RESULTS_DIR/hmm/PRK11815.tbl | awk '{print $1}' > $RESULTS_DIR/dusA_prk.txt
}

############################################
# Step 12: Fetch integrase sequences
############################################
fetch_integrase_sequences() {
    echo "[13] Fetch integrase sequences"

    cat $RESULTS_DIR/integrase_ids.txt \
        | epost -db protein \
        | efetch -format fasta \
        > $RESULTS_DIR/integrase.faa
}

############################################
# Step 13: Phylogenetic tree
############################################
phylogeny() {
    echo "[14] Phylogeny"

    mafft --maxiterate 1000 --globalpair \
        $RESULTS_DIR/integrase.faa \
        > $RESULTS_DIR/aln.fa

    iqtree -s $RESULTS_DIR/aln.fa \
        -st AA -m MFP \
        -bb 1000 -alrt 1000 \
        -nt AUTO \
        -pre $RESULTS_DIR/tree
}

############################################
# MAIN
############################################

usage() {
    echo "Usage: $0 [all]"
    echo ""
    echo "Pipeline steps:"
    echo "  all  Run full IntdusA homolog pipeline"
}

case "${1:-all}" in

    all)
        echo "=============================="
        echo "IntdusA pipeline started"
        echo "=============================="

        download_metadata
        download_gff
        download_proteins

        merge_fasta
        run_blast
        extract_integrase_ids

        extract_features
        extract_upstream
        extract_neighbor_ids
        fetch_neighbor_sequences

        run_hmm

        fetch_integrase_sequences
        phylogeny

        echo "=============================="
        echo "Pipeline completed successfully"
        echo "=============================="
        ;;

    -h|--help)
        usage
        ;;

    *)
        echo "Error: unknown option '$1'"
        usage
        exit 1
        ;;
esac