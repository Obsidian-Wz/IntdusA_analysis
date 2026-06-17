#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Pipeline: Structural Feature Extraction for IntdusA Homologs (AB Domain and Linker)
Author: Zhao Wang
"""

import sys
import os
import glob
import csv
import shutil
from Bio import AlignIO
from Bio.PDB import PDBParser, DSSP
from collections import OrderedDict

# ==============================================================================
# 1. Global Configurations
# ==============================================================================
# Dynamic path settings
ALN_FILE     = "./data/IntdusA_Protein_aln.fasta"
PDB_DIR      = "./data/pdb_structures"

# Automatically locate mkdssp binary from the active environment
# If not found in PATH, falls back to a custom user-defined path
DSSP_BINARY = shutil.which("mkdssp") or "/path/to/your/custom/mkdssp"

# Reference sequence specifications
REF_ID       = "WP_133320116.1"

# Domain boundaries relative to reference sequence coordinates (1-based)
REGIONS_TO_ANALYZE = {
    "AB_Domain": {"start": 1, "end": 58, "out_csv": "ab_domain_secondary_structure_results.csv"},
    "Linker":    {"start": 59, "end": 68, "out_csv": "linker_secondary_structure_results.csv"}
}

# ==============================================================================
# 2. Structural & Sequence Processing Functions
# ==============================================================================
def find_pdb_file(pdb_dir, seq_id):
    """
    Scans the PDB directory for files matching the given sequence ID prefix.
    Returns the absolute path of the first validated .pdb file.
    """
    pattern = os.path.join(pdb_dir, seq_id + '*')
    matching_files = glob.glob(pattern)
    pdb_files = [f for f in matching_files if f.endswith('.pdb')]
    return pdb_files[0] if pdb_files else None


def map_ref_region_to_columns(alignment, ref_name, ref_start, ref_end):
    """
    Maps 1-based structural coordinates of a reference sequence to the 
    corresponding column indices (0-based, gap-inclusive) within an MSA matrix.
    """
    ref_record = None
    for record in alignment:
        if record.id.startswith(ref_name):
            ref_record = record
            break
            
    if ref_record is None:
        sys.stderr.write(f"Error: Reference sequence {ref_name} not found in alignment.\n")
        sys.exit(1)

    pos2col = OrderedDict()
    col = 0
    orig_pos = 1
    for char in str(ref_record.seq):
        if char != '-':
            pos2col[orig_pos] = col
            orig_pos += 1
        col += 1

    if ref_start < 1 or ref_end > orig_pos - 1:
        sys.stderr.write(f"Error: Boundary coordinates out of range for {ref_name} (max: {orig_pos-1}).\n")
        sys.exit(1)

    return pos2col[ref_start], pos2col[ref_end]


def extract_region_from_alignment(alignment, start_col, end_col):
    """
    Extracts substrings spanning a given column window from all MSA tracks,
    automatically discarding insertion gaps (-) to return unaligned structural targets.
    """
    regions = {}
    for record in alignment:
        seq = str(record.seq)
        region = seq[start_col:end_col + 1].replace('-', '')
        regions[record.id] = region
    return regions


def get_secondary_structure(pdb_file, dssp_cmd, chain_id='A'):
    """
    Executes standard DSSP algorithms to resolve residue-specific secondary 
    structure topologies for a designated protein chain inside a PDB model.
    """
    if not os.path.exists(pdb_file):
        sys.stderr.write(f"Warning: PDB file {pdb_file} missing.\n")
        return {}
        
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    model = structure[0]
    
    try:
        dssp = DSSP(model, pdb_file, dssp=dssp_cmd)
    except Exception as e:
        sys.stderr.write(f"DSSP computation failed for {pdb_file}: {e}\n")
        return {}
        
    ss_dict = {}
    for key in dssp.keys():
        if key[0] != chain_id:
            continue
        res_id = key[1][1]
        ss_code = dssp[key][2]
        ss_dict[res_id] = ss_code
    return ss_dict


def analyze_target_region(alignment, region_name, bounds):
    """
    Core profiling execution: maps alignments, retrieves secondary structures,
    evaluates helix content constraints, and populates structured feature matrices.
    """
    print(f"\nProcessing target region: {region_name} ({bounds['start']}-{bounds['end']})")
    
    start_col, end_col = map_ref_region_to_columns(alignment, REF_ID, bounds['start'], bounds['end'])
    regions = extract_region_from_alignment(alignment, start_col, end_col)
    
    results = []
    for seq_id, region_seq in regions.items():
        if not region_seq:
            continue
            
        pdb_file = find_pdb_file(PDB_DIR, seq_id)
        if pdb_file is None:
            continue

        ss_dict = get_secondary_structure(pdb_file, DSSP_BINARY, chain_id='A')
        if not ss_dict:
            continue

        # Extract native, gapless amino acid sequence tracking
        raw_seq = ""
        for record in alignment:
            if record.id == seq_id:
                raw_seq = str(record.seq).replace('-', '')
                break
        
        if not raw_seq:
            continue

        # Coordinate matching between MSA window fragments and native sequence tracks
        start_in_raw = raw_seq.find(region_seq)
        if start_in_raw == -1:
            continue
            
        region_start_raw = start_in_raw + 1
        region_end_raw = region_start_raw + len(region_seq) - 1

        # Calculate structural characteristics within coordinates
        helix_count = 0
        total_residues = 0
        ss_types = []
        
        for res_num in range(region_start_raw, region_end_raw + 1):
            if res_num in ss_dict:
                ss = ss_dict[res_num]
                ss_types.append(ss)
                total_residues += 1
                if ss in ('H', 'G', 'I'):  # alpha-helix, 3-10 helix, pi-helix definitions
                    helix_count += 1
            else:
                ss_types.append('?')

        has_helix = helix_count >= 3
        results.append({
            'ID': seq_id,
            'Region_sequence': region_seq,
            'Region_length': len(region_seq),
            'Raw_start': region_start_raw,
            'Raw_end': region_end_raw,
            'SS_codes': ''.join(ss_types),
            'Helix_count': helix_count,
            'Total_residues': total_residues,
            'Has_helix': has_helix,
            'Alignment_start': start_col,
            'Alignment_end': end_col
        })
    return results


# ==============================================================================
# 3. Pipeline Main Entrance
# ==============================================================================
def main():
    print(f"Initializing structural feature analysis workflow.")
    print(f"DSSP Binary Path: {DSSP_BINARY}")
    output_dir = "./results"
    os.makedirs(output_dir, exist_ok=True)

    if not os.path.exists(ALN_FILE):
        sys.stderr.write(f"Critical Error: MSA input file '{ALN_FILE}' not found.\n")
        sys.exit(1)

    alignment = AlignIO.read(ALN_FILE, "fasta")
    print(f"Successfully loaded MSA dataset containing {len(alignment)} homologous tracks.")

    # Loop over predefined distinct functional topological domains
    for region_name, bounds in REGIONS_TO_ANALYZE.items():
        results = analyze_target_region(alignment, region_name, bounds)
        
        if results:
            output_path = os.path.join(output_dir, bounds['out_csv'])
            
            fieldnames = ['ID', 'Region_sequence', 'Region_length', 'Raw_start', 'Raw_end',
                          'SS_codes', 'Helix_count', 'Total_residues', 'Has_helix', 
                          'Alignment_start', 'Alignment_end']
                          
            with open(output_path, 'w', newline='', encoding='utf-8') as csvfile:
                writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
                writer.writeheader()
                for r in results:
                    writer.writerow(r)
            print(f"Successfully exported structural matrix to -> {output_path}")
        else:
            print(f"Warning: No valid results computed for target domain: {region_name}")

if __name__ == "__main__":
    main()