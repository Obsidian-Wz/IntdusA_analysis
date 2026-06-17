#!/usr/bin/env Rscript

# ==============================================================================
# Pipeline: Statistical & Topological Analysis of IntdusA Homologs
# Author: Zhao Wang
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment Initialization & Dependency Management
# ------------------------------------------------------------------------------
required_packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "vcd", "ggpubr", "FSA", "rstatix", "grid", "Cairo")
missing_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]

if (length(missing_packages) > 0) {
  message("Installing missing dependencies dynamically: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org/")
}

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vcd)
library(ggpubr)
library(FSA)
library(rstatix)
library(grid)
library(Cairo)

# Define Dynamic Path Context (Ensure execution from repository root directory)
INPUT_METADATA <- "./data/Int_data_example.xlsx"
LINKER_CSV     <- "./data/linker_secondary_structure_example.csv"
AB_DOMAIN_CSV  <- "./data/ab_domain_secondary_structure_example.csv"
OUTPUT_DIR     <- "./results"

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

# Color-blind friendly palette matching Nature Reviews graphic aesthetics
SUBGROUP_COLORS <- c("#D2848DFF", "#7BBCD5FF", "#D0E2AFFF", "#F5DB99FF")
TARGET_SUBGROUPS <- c("Subgroup 1", "Subgroup 2", "Subgroup 3", "Subgroup 4")

# Validate core metadata existence before parsing
if (!file.exists(INPUT_METADATA)) {
  stop(paste("Critical Error: Missing required experimental metadata sheet at", INPUT_METADATA))
}

metadata <- read_excel(INPUT_METADATA)

# ==============================================================================
# 2. Part I: Linker Region α-Helix Distribution & Association Testing
# ==============================================================================
message("\n--- Executing Part I: Linker Region Analyses ---")

if (file.exists(LINKER_CSV)) {
  linker_raw <- read.csv(LINKER_CSV, stringsAsFactors = FALSE)
  
  # Structural merge and classification type casting
  linker_df <- linker_raw %>%
    inner_join(metadata, by = c("ID" = "protein_id")) %>%
    filter(Subgroup %in% TARGET_SUBGROUPS) %>%
    mutate(
      Has_helix = as.logical(Has_helix),
      Subgroup = factor(Subgroup, levels = TARGET_SUBGROUPS)
    )
  
  # Contingency Table Construction & Non-parametric Association Analysis
  contingency_matrix <- table(linker_df$Has_helix, linker_df$Subgroup)
  print("Categorical Contingency Matrix (Helix Presence vs Subgroup):")
  print(contingency_matrix)
  
  chisq_test_res <- chisq.test(contingency_matrix)
  print(chisq_test_res)
  
  print("Proportional Breakdown Matrix (Columns normalized):")
  print(prop.table(contingency_matrix, margin = 2))
  
  # Calculate distribution metrics for Violin Plots
  linker_quartiles <- linker_df %>%
    group_by(Subgroup) %>%
    summarise(
      n = n(),
      median = median(Helix_count, na.rm = TRUE)
    )
  
  # Plot A: Violin Distribution of Helix Residue Counts
  p_linker <- ggplot(linker_df, aes(x = Subgroup, y = Helix_count, fill = Subgroup)) +
    geom_violin(alpha = 0.5, trim = FALSE, scale = "width", color = "black", size = 0.2) +
    geom_segment(data = linker_quartiles,
                 aes(x = as.numeric(Subgroup) - 0.25, xend = as.numeric(Subgroup) + 0.25,
                     y = median, yend = median),
                 color = "black", size = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
    scale_fill_manual(values = SUBGROUP_COLORS) +
    labs(
      title = "Helix Residue Counts in Linker Region",
      x = "",
      y = "Number of Helix Residues"
    ) +
    theme_classic(base_size = 18) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      axis.text = element_text(color = "black", size = 16),
      axis.title.y = element_text(size = 18),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid = element_blank()
    ) +
    stat_compare_means(method = "kruskal.test",
                       label.x = 1, label.y = max(linker_df$Helix_count) + 7,
                       size = 6) +
    stat_compare_means(
      comparisons = list(c("Subgroup 1", "Subgroup 2"), c("Subgroup 1", "Subgroup 3"), c("Subgroup 1", "Subgroup 4")),
      method = "wilcox.test",
      label = "p.signif",
      step.increase = 0.15,
      size = 6
    )
  
  # High-resolution vector output via Cairo
  linker_pdf_path <- file.path(OUTPUT_DIR, "linker_helix_count.pdf")
  CairoPDF(linker_pdf_path, width = 6, height = 5)
  print(p_linker)
  dev.off()
  message(paste("Successfully exported Plot ->", linker_pdf_path))
} else {
  warning("Skipping Part I: Target CSV file not found for Linker tracking.")
}

# ==============================================================================
# 3. Part II: AB Domain Topological Length Variations Analysis
# ==============================================================================
message("\n--- Executing Part II: AB Domain Topological Profiling ---")

if (file.exists(AB_DOMAIN_CSV)) {
  ab_raw <- read.csv(AB_DOMAIN_CSV, stringsAsFactors = FALSE)
  
  # Standardize alignment dataset
  ab_df <- ab_raw %>%
    inner_join(metadata, by = c("ID" = "protein_id")) %>%
    filter(Subgroup %in% TARGET_SUBGROUPS) %>%
    mutate(Subgroup = factor(Subgroup, levels = TARGET_SUBGROUPS))
  
  # Core Descriptive Statistics
  summary_stats <- ab_df %>%
    group_by(Subgroup) %>%
    summarise(
      n = n(),
      mean_len   = mean(AB_length, na.rm = TRUE),
      sd_len     = sd(AB_length, na.rm = TRUE),
      median_len = median(AB_length, na.rm = TRUE),
      min_len    = min(AB_length, na.rm = TRUE),
      max_len    = max(AB_length, na.rm = TRUE)
    )
  print("Descriptive Structural Metrics Across Subgroups:")
  print(summary_stats)
  
  # Multi-group Non-parametric Significance Diagnostics
  kruskal_res <- kruskal.test(AB_length ~ Subgroup, data = ab_df)
  print(kruskal_res)
  
  # Dunn Post-Hoc Pairwise Comparisons with Bonferroni correction controls
  dunn_result <- ab_df %>%
    dunn_test(AB_length ~ Subgroup, p.adjust.method = "bonferroni")
  
  print("Dunn's Post-Hoc Pairwise Comparisons (Bonferroni corrected):")
  print(dunn_result)
  
  # Extract Quartile distribution lines for customized overlay plots
  ab_quartiles <- ab_df %>%
    group_by(Subgroup) %>%
    summarise(
      median = median(AB_length, na.rm = TRUE)
    )
  
  # Plot B: Violin Distribution of AB Structural Domain Length
  p_ab <- ggplot(ab_df, aes(x = Subgroup, y = AB_length, fill = Subgroup)) +
    geom_violin(alpha = 0.5, trim = FALSE, scale = "width", color = "black", size = 0.2) +
    geom_segment(data = ab_quartiles,
                 aes(x = as.numeric(Subgroup) - 0.25, xend = as.numeric(Subgroup) + 0.25,
                     y = median, yend = median),
                 color = "black", size = 0.5) +
    scale_fill_manual(values = SUBGROUP_COLORS) +
    labs(
      title = "AB Domain Length Distribution",
      x = "",
      y = "AB Domain Length (Amino Acids)"
    ) +
    theme_classic(base_size = 18) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      axis.text = element_text(color = "black", size = 16),
      axis.title = element_text(size = 18),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid = element_blank()
    ) +
    stat_compare_means(method = "kruskal.test",
                       label.x = 1, label.y = max(ab_df$AB_length) + 15,
                       size = 6) +
    stat_compare_means(
      comparisons = list(c("Subgroup 1", "Subgroup 2"), c("Subgroup 2", "Subgroup 3"), c("Subgroup 2", "Subgroup 4")),
      method = "wilcox.test",
      label = "p.signif",
      step.increase = 0.15,
      size = 6
    )
  
  # High-resolution vector output via Cairo
  ab_pdf_path <- file.path(OUTPUT_DIR, "ab_domain_length.pdf")
  CairoPDF(ab_pdf_path, width = 6, height = 5)
  print(p_ab)
  dev.off()
  message(paste("Successfully exported Plot ->", ab_pdf_path))
} else {
  warning("Skipping Part II: Target CSV file not found for AB domain tracking.")
}

message("\nWorkflow Complete. All calculations successfully saved to './results/'.")
