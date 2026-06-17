# IntdusA analysis Pipeline

A high-performance computational framework and reproducible bioinformatic workflow designed for the systemic mining, structural characterization, macro-evolutionary tracking, and precision junction profiling of natural Integrative and Mobilizable Elements (IMEs) sub-functionalized by the *IntdusA* tyrosine-type integrase family.

---

## Repository Layout & Architectural Topology

Ensure your workspace precisely mirrors the directory structure detailed below. The 7 core automated analysis scripts reside permanently at the top-level repository root:

```text
IntdusA_IME_Pipeline/
├── 01_IntdusA_homolog_pipeline.sh      # Homolog mining & core phylogeny pipeline
├── 02_motif_analysis_pipeline.R        # Evolutionary divergence and motif composition analysis
├── 03_extract_domain_features.py       # Secondary structure parsing
├── 04_analyze_structural_features.R    # Quantitative structural domain statistics
├── 05_visualize_sankey_distribution.R  # Taxonomical macro-distribution mapping
├── 06_sequence_extraction_pipeline.sh  # Flanking core truncation
├── 07_identify_attL_islands.R          # Intact genomic island identification
├── README.md                           # Comprehensive user operations guide
├── data/                               # Immutable input asset depository
│   ├── gcf_ids_example.txt             # Baseline NCBI genomic retrieval matrix
│   ├── Int.fasta                       # Reference IntdusA query templates
│   ├── PF01207.hmm                     # Pfam model profile: tRNA-dihydrouridine synthase DusA
│   ├── PRK11815.hmm                    # NCBIfam model profile: tRNA-dihydrouridine synthase DusA
│   ├── fimo_example.tsv                # Integrase FIMO motif scanner matrix
│   ├── Int_data_example.xlsx           # Structural cohort traits metadata
│   ├── IntdusA_Protein_aln.fasta       # Multiple sequence alignment of target integrases
│   ├── linker_secondary_structure_example.csv
│   ├── ab_domain_secondary_structure_example.csv
│   ├── nucl.fasta                      # Multi-genome raw nucleotide sequence repository
│   ├── Int_neighbor_example.xlsx       # Flanking locus genomic structural metadata
│   └── pdb_structures/                 # High-fidelity protein structural assets
│       ├── WP_111726672.1_ptm_model_1_seed_000.pdb
│       ├── WP_207822949.1_site-specific_integrase__Brevundimonas_pondensis_ptm_model_1_seed_000.pdb
│       ├── WP_133320116.1_ptm_model_1_seed_000.pdb
│       ├── WP_222241606.1_tyrosine-type_recombinase_integrase__Pseudoalteromonas_piscicida__unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb
│       └── WP_198318940.1_ptm_model_1_seed_000.pdb
└── results/                            # Headless output sink (Programmatically initialized)
```

# Execution Workflow & Data Dependency Architecture

All analyses should be executed from the repository root directory. Input datasets are stored in `./data/`, and all generated outputs are written to `./results/`.

---

# Stage 1. Homolog Mining & Phylogenetic Core Reconstruction

## 01_IntdusA_homolog_pipeline.sh

**Description**

Genome-scale identification of IntdusA homologs using BLAST and HMMER, followed by reconstruction of the IntdusA phylogeny.

### Inputs

```text
./data/gcf_ids_example.txt
./data/Int.fasta
./data/PF01207.hmm
./data/PRK11815.hmm
```

### Outputs

```text
./results/blast.tsv
./results/integrase_ids.txt
./results/upstream.gff3
./results/neighbor_ids.txt
./results/Neighbor_Proteins.fasta
./results/dusA_pf.txt
./results/dusA_prk.txt
./results/integrase.faa
./results/aln.fa
./results/tree
```

---

## 02_motif_analysis_pipeline.R

**Description**

Assessment of the relationship between motif composition and IntdusA diversification.

### Inputs

```text
./data/fimo_example.tsv
./data/Int_data_example.xlsx
```

### Outputs

```text
./results/fimo_qvalue_matrix.xlsx
./results/fimo_binary_matrix.xlsx
./results/forest_dusA_sigmotifs.pdf
./results/Genus_Subgroup_Distribution.pdf
./results/subgroup_sample_counts.pdf
./results/motif_attR_PCA_all.pdf
./results/PCA_Marginal_Ridges_Composite.pdf
```

---

# Stage 2. IntdusA Domain Feature Extraction

## 03_extract_domain_features.py

**Description**

Extraction of AB domains and linker regions from predicted IntdusA structural models.

### Inputs

```text
./data/IntdusA_Protein_aln.fasta
./data/pdb_structures/*.pdb
```

### Outputs

```text
./results/ab_domain_secondary_structure_results.csv
./results/linker_secondary_structure_results.csv
```

---

## 04_analyze_structural_features.R

**Description**

Comparative analysis of AB-domain length and linker helicity across IntdusA subgroups.

### Inputs

```text
./data/Int_data_example.xlsx
./data/linker_secondary_structure_example.csv
./data/ab_domain_secondary_structure_example.csv
```

### Outputs

```text
./results/linker_helix_count.pdf
./results/ab_domain_length.pdf
```

---

# Stage 3. Exploration of *dusA* and Potential Integration Sites in Bacterial Genomes

## 05_visualize_sankey_distribution.R

**Description**

Visualization of hierarchical associations between IntdusA and *dusA* across bacterial taxonomy.

### Inputs

```text
Dataset_S2.xlsx (provided as Supplementary Data associated with the manuscript)
```

### Outputs

```text
./results/Bacteria_dusA_Int.pdf
./results/Genus.pdf
```

---

# Stage 4. Prediction and Extraction of att Sequences

## 06_sequence_extraction_pipeline.sh

**Description**

Prediction and extraction of *att* sequences based on imperfect direct-repeat features shared between attL and attR.

### Inputs

```text
./data/nucl.fasta
```

### Outputs

```text
./results/attR_region.fa
./results/attR_region.aln.fa
./results/attR_22bp.fasta
./results/downstream_region.fa
./results/blast_results.txt
```

---

## 07_identify_attL_islands.R

**Description**

Identification of *att* boundaries and estimation of IntdusA-associated IME length distributions.

### Inputs

```text
./data/Int_neighbor_example.xlsx
```

Additional inputs are generated dynamically from upstream pipeline outputs.

### Outputs

```text
./results/attR_regions.bed
./results/dusA_downstream_100kb.bed
./results/attL_22bp.bed
./results/attL_genome_final.bed
./results/islands.bed
./results/IME_Length_Raincloud.pdf
```

---

# Computational Requirements

The workflow was developed and tested on Linux-based systems (CentOS 7+ and Ubuntu 20.04+).

## R Environment (≥ 4.2)

Required packages:

```r
dplyr
tidyr
readr
ggplot2
gghalves
openxlsx
Cairo
```

---

## Python Environment (≥ 3.9)

Required packages:

```python
biopython
numpy
pandas
```

---

## External Dependencies

Required command-line tools:

```text
MAFFT     >= 7.5
SeqKit    >= 2.3
BLAST+    >= 2.14
HMMER     >= 3.3
```