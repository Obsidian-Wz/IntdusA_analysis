#!/usr/bin/env Rscript

# ==============================================================================
# Pipeline: Coordinate Parsing, BLAST Filtering & IME Boundary Mapping
# Author: Zhao Wang
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Dependency Management & Environment Setup
# ------------------------------------------------------------------------------
required_packages <- c("openxlsx", "dplyr", "readr", "stringr", "tidyr")
missing_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]

if (length(missing_packages) > 0) {
  message("Installing missing R dependencies dynamically: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org/")
}

library(openxlsx)
library(dplyr)
library(readr)
library(stringr)
library(tidyr)

# Reproducible relative path declarations
INPUT_XLSX           <- "./data/Int_neighbor_example.xlsx"
BLAST_RAW            <- "./results/blast_results.txt"
OUTPUT_ATTR_BED      <- "./results/attR_regions.bed"
OUTPUT_100KB_BED     <- "./results/dusA_downstream_100kb.bed"
OUTPUT_ATTL_BED      <- "./results/attL_22bp.bed"
OUTPUT_ATTL_GENOME   <- "./results/attL_genome_final.bed"
OUTPUT_ISLAND_BED    <- "./results/islands.bed"

if (!file.exists(INPUT_XLSX)) {
  stop(paste("Critical Error: Core genomic data source missing at location:", INPUT_XLSX))
}

gff_df <- read.xlsx(INPUT_XLSX) %>%
  mutate(
    start_original = as.numeric(start),
    end_original = as.numeric(end)
  )

# ------------------------------------------------------------------------------
# 2. Section I: Demarcating attR flanking regions (250 bp window)
# ------------------------------------------------------------------------------
message("Parsing flank topologies for attR 250bp multi-sequence alignment windows...")

bed_attr <- gff_df %>%
  filter(UpstreamType == "dusA") %>%
  transmute(
    chrom = seqnames,
    start_tmp = ifelse(strand == "+", pmax(0, start_original - 50), pmax(0, end_original + 50)),
    end_tmp   = ifelse(strand == "+", start_original + 200, end_original - 200),
    name = protein_id,
    score = ".",
    strand = strand
  ) %>%
  mutate(
    start = pmin(start_tmp, end_tmp),
    end   = pmax(start_tmp, end_tmp)
  ) %>%
  select(chrom, start, end, name, score, strand)

write.table(bed_attr, OUTPUT_ATTR_BED, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(paste("Exported attR structural seed matrices ->", OUTPUT_ATTR_BED))

# ------------------------------------------------------------------------------
# 3. Section II: Extrapolating 100 kb screening zones for attL detection
# ------------------------------------------------------------------------------
message("Extrapolating 100 kb scanning windows for distal attL alignment pools...")

bed_100kb <- gff_df %>%
  filter(UpstreamType == "dusA") %>%
  transmute(
    chrom = seqnames,
    start_tmp = ifelse(strand == "+", start_original, end_original),
    end_tmp   = ifelse(strand == "+", pmax(0, start_original - 100000), end_original + 100000),
    name = protein_id,
    score = ".",
    strand = strand
  ) %>%
  mutate(
    start = pmin(start_tmp, end_tmp),
    end   = pmax(start_tmp, end_tmp)
  ) %>%
  select(chrom, start, end, name, score, strand)

write.table(bed_100kb, OUTPUT_100KB_BED, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(paste("Exported 100kb flanking screening fields ->", OUTPUT_100KB_BED))

# ------------------------------------------------------------------------------
# INTERMISSION NOTICE: Execution must yield to shell processing before Stage 4
# ------------------------------------------------------------------------------
if (!file.exists(BLAST_RAW)) {
  message("\n[NOTICE] Standalone Mode: Upstream BLAST results file '", BLAST_RAW, "' not generated yet.")
  message("Please execute the bash command scripts before running Stage 4 of this script.\n")
} else {
  # ----------------------------------------------------------------------------
  # 4. Section III: Post-BLAST Filtering & Precise attL Alignment Patching
  # ----------------------------------------------------------------------------
  message("Processing downstream short-read BLAST matrices for attL candidate evaluation...")
  
  # Define standard BLAST tabular (-outfmt 6) field nomenclature
  blast_cols <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
                  "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  
  blast_results <- read_tsv(
    BLAST_RAW, 
    col_names = blast_cols, 
    col_types = cols()
  )
  
  filtered_blast <- blast_results %>%
    filter(evalue < 1e-3) %>%
    filter(send > sstart) %>%
    group_by(sseqid) %>%
    arrange(evalue, desc(bitscore)) %>%
    slice(1) %>%
    ungroup()
  
  # Structural length coordinate calculation back-patching
  bed_attl_local <- filtered_blast %>%
    mutate(
      chrom = sseqid,
      strand = "+",
      padding_left = qstart - 1,
      padding_right = 22 - qend,
      start = pmax(0, sstart - padding_left - 1),
      end = send + padding_right,
      name = qseqid,
      score = "."
    ) %>%
    select(chrom, start, end, name, score, strand)
  
  write_tsv(bed_attl_local, OUTPUT_ATTL_BED, col_names = FALSE)
  
  # ----------------------------------------------------------------------------
  # 5. Section IV: Mapping Coordinates Back to Source Genome Layouts
  # ----------------------------------------------------------------------------
  message("Projecting subseq coordinates back into original global genome coordinate spaces...")
  
  dusA_bed_ref <- read_tsv(OUTPUT_100KB_BED, col_names = c("chrom_original", "start_region", "end_region", "name_original", "score_original", "strand_original"), col_types = cols())
  
  attL_parsed <- bed_attl_local %>%
    separate(chrom, into = c("chrom_original", "range"), sep = ":", remove = FALSE) %>%
    separate(range, into = c("start_region_extracted", "end_region_extracted"), sep = "-", convert = TRUE) %>%
    left_join(dusA_bed_ref[, c("chrom_original", "strand_original")], by = "chrom_original") %>%
    distinct()
  
  mapped_genome <- attL_parsed %>%
    mutate(
      start_mapped = ifelse(strand_original == "+", start_region_extracted + (start - 1), end_region_extracted - start + 1),
      end_mapped   = ifelse(strand_original == "+", start_region_extracted + (end - 1), end_region_extracted - end + 1)
    )
  
  attL_bed_final <- mapped_genome %>%
    mutate(
      start_bed = pmin(start_mapped, end_mapped),
      end_bed   = pmax(start_mapped, end_mapped),
      name      = paste0("attL_", row_number()),
      score     = ".",
      strand    = strand_original
    ) %>%
    select(chrom_original, start_bed, end_bed, name, score, strand)
  
  write_tsv(attL_bed_final, OUTPUT_ATTL_GENOME, col_names = FALSE)
  
  # ----------------------------------------------------------------------------
  # 6. Section V: Final Integration of IME Island Boundary BED Matrix
  # ----------------------------------------------------------------------------
  message("Synthesizing unified genomic coordinates to determine candidate intact IMEs...")
  
  dusA_data <- read.xlsx(INPUT_XLSX) %>%
    filter(UpstreamType == "dusA") %>%
    select(seqnames, start, end, strand, protein_id) %>%
    mutate(seqnames = as.character(seqnames), start = as.numeric(start), end = as.numeric(end))
  
  combined_islands <- dusA_data %>%
    inner_join(attL_bed_final, by = c("seqnames" = "chrom_original"), suffix = c("_dusA", "_attL")) %>%
    mutate(
      island_start = ifelse(strand_dusA == "+", start_bed, start),
      island_end   = ifelse(strand_dusA == "+", end, end_bed),
      final_start  = pmin(island_start, island_end) - 1,
      final_end    = pmax(island_start, island_end),
      island_id    = paste(seqnames, final_start + 1, final_end, sep = "_"),
      score        = ".",
      Length_bp    = final_end - final_start + 1
    ) %>%
    select(seqnames, final_start, final_end, island_id, score, strand = strand_dusA, Length_bp)
  
  write_tsv(combined_islands, OUTPUT_ISLAND_BED, col_names = FALSE)
  message(paste("Execution complete! Consolidated functional structural records saved to ->", OUTPUT_ISLAND_BED))
}

# ------------------------------------------------------------------------------
# 7. Section VI: High-Resolution Raincloud Visualization of Computed IME Lengths
# ------------------------------------------------------------------------------
# 7.1 Dependency Validation & Loading
required_packages <- c("ggplot2", "Cairo", "gghalves", "dplyr", "RColorBrewer", "openxlsx")
missing_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]

if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org/")
}

library(ggplot2)
library(Cairo)
library(gghalves)
library(dplyr)
library(RColorBrewer)
library(openxlsx)

OUTPUT_PDF  <- "./results/IME_Length_Raincloud.pdf"

# 7.2 Data Filtering & Vector Space Expansion
df_plot <- combined_islands %>%
  filter(!is.na(Length_bp), Length_bp > 0) %>%
  mutate(Group = "IME") # Dummy indexing factor for ggplot structural alignment

med_val <- median(df_plot$Length_bp, na.rm = TRUE)
message(paste("Calculated structural cohort median sequence distance:", med_val, "bp"))

# Extend Y axis slightly to optimize upper margin padding constraints
ymax_extended <- max(df_plot$Length_bp) * 1.01

# 7.3 Generating Asymmetric Raincloud Graph (Flat Vector Style)
message("Rendering raincloud distribution plots")

p_len <- ggplot(df_plot, aes(x = Group, y = Length_bp, fill = Group)) +
  
  # Left Flank: Probability density half-violin cloud
  gghalves::geom_half_violin(
    side = "l",
    alpha = 0.4,
    trim = FALSE,
    color = "black",
    linewidth = 1.0
  ) +
  
  # Right Flank: Individual data points jittered rain shower
  gghalves::geom_half_point(
    side = "r",
    size = 1.5,
    alpha = 0.6,
    shape = 21,
    stroke = 0.6,
    aes(color = Group)
  ) +
  
  # Central Pillar: Standard boxplot summary anchoring core quantiles
  geom_boxplot(
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.6,
    position = position_nudge(x = 0.2),
    color = "black",
    linewidth = 1.0
  ) +
  
  # Coordinate Scaling adjustment parameters 
  scale_y_continuous(
    breaks = seq(0, ymax_extended, by = 20000),
    limits = c(0, ymax_extended),
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  # Premium color palette mappings matching Nature style palettes
  scale_fill_manual(values = c("IME" = "#f6bd60")) +
  scale_color_manual(values = c("IME" = "#5e503f")) +
  
  labs(
    x = NULL,
    y = "IME Length (bp)",
    title = "Length Distribution of Candidate IntdusA-associated IMEs"
  ) +
  
  # Cross-platform safe sans typography foundation deployment
  theme_minimal(base_family = "sans", base_size = 15) +
  theme(
    strip.text      = element_text(size = 16, face = "bold"),
    axis.text.x     = element_text(size = 25, face = "bold"),
    axis.text.y     = element_text(size = 25, face = "bold"),
    axis.title.y    = element_text(size = 25, face = "bold"),
    plot.title      = element_text(size = 25, face = "bold", hjust = 0.5),
    legend.position = "none",
    panel.grid      = element_blank(),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 1.1),
    axis.line       = element_line(color = "black", linewidth = 0.9)
  )

# Export the high-resolution vector layout via Cairo engine
CairoPDF(OUTPUT_PDF, width = 6, height = 6)
print(p_len)
dev.off()

message(paste("Successfully serialized publication-ready asset to ->", OUTPUT_PDF))

