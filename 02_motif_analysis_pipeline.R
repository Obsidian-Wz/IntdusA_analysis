#!/usr/bin/env Rscript

# ==============================================================================
# Pipeline: Evolutionary Divergence and Motif Composition Analysis of IntdusA
# Author: Zhao Wang
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment Setup & Dependency Loading
# ------------------------------------------------------------------------------
required_packages <- c(
  "dplyr", "tidyr", "readr", "ggplot2", "scales", "openxlsx", 
  "logistf", "vegan", "Biostrings", "gridExtra", "grid", 
  "Cairo", "showtext", "cowplot", "ggridges"
)

# Automated package check and conditional detachment/loading
missing_pkgs <- required_packages[
  !sapply(required_packages,
          requireNamespace,
          quietly = TRUE)
]

print(missing_pkgs)


library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(scales)
library(openxlsx)
library(logistf)
library(vegan)
library(Biostrings)
library(gridExtra)
library(grid)
library(Cairo)
library(showtext)
library(cowplot)
library(ggridges)

# Define project-level directory structure for reproducibility
DATA_DIR    <- "./data"
RESULTS_DIR <- "./results"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

# Global aesthetic definitions: Color palettes for Motifs
motif_colors <- c(
  "Motif-1"  = "#d870a9", "Motif-2"  = "#34bc9d", "Motif-3"  = "#a8b9cb",
  "Motif-4"  = "#cabee9", "Motif-5"  = "#8bc163", "Motif-6"  = "#b2dfdb",
  "Motif-7"  = "#3bb0d6", "Motif-8"  = "#da4453", "Motif-9"  = "#ee6100",
  "Motif-10" = "#f6ba59", "Motif-11" = "#4b8ad6", "Motif-12" = "#977bd5"
)
absent_color <- "#c8c8c8"

# ------------------------------------------------------------------------------
# 2. FIMO Motif Data Processing & Binarization
# ------------------------------------------------------------------------------
message("[1/6] Processing and binarizing FIMO motif entries...")

fimo_file <- file.path(DATA_DIR, "fimo_example.tsv")
if (file.exists(fimo_file)) {
  fimo_df <- read_tsv(fimo_file, comment = "#", show_col_types = FALSE)
  
  # Filter motifs by rigorous statistical threshold
  fimo_filtered <- fimo_df %>% filter(`q-value` <= 1e-5)
  
  motif_order <- c("MEME-2", "MEME-6", "MEME-8", "MEME-5", "MEME-11", "MEME-7", 
                   "MEME-9", "MEME-10", "MEME-12", "MEME-4", "MEME-3", "MEME-1")
  
  # Convert long format to wide q-value matrix
  fimo_qmatrix <- fimo_filtered %>%
    select(sequence_name, motif_alt_id, `q-value`) %>%
    group_by(sequence_name, motif_alt_id) %>%
    summarise(qvalue = min(`q-value`), .groups = "drop") %>%
    pivot_wider(names_from = motif_alt_id, values_from = qvalue, values_fill = 1.0) %>%
    select(sequence_name, all_of(motif_order))
  
  write.xlsx(fimo_qmatrix, file.path(RESULTS_DIR, "fimo_qvalue_matrix.xlsx"))
  
  # Transform into binarized presence/absence matrix (1 = Present, 0 = Absent)
  mat_binary <- fimo_qmatrix %>% tibble::column_to_rownames("sequence_name") %>% as.matrix()
  mat_binary <- ifelse(mat_binary < 1.0, 1, 0) # matching q-value <= 1e-5 thresholded entries
  mat_binary <- as.data.frame(mat_binary) %>% tibble::rownames_to_column("protein_id")
  
  write.xlsx(mat_binary, file.path(RESULTS_DIR, "fimo_binary_matrix.xlsx"))
} else {
  message("Warning: fimo.tsv not found in data directory. Skipping binarization step.")
}

# ------------------------------------------------------------------------------
# 3. Logistic Regression: Association of Motifs with dusA Targeting
# ------------------------------------------------------------------------------
message("[2/6] Executing standard and Firth's penalized logistic regressions...")

full_df_path <- file.path(DATA_DIR, "Int_data_example.xlsx")
if (file.exists(full_df_path)) {
  full_df <- read.xlsx(full_df_path)
  clade1_df <- full_df %>% filter(branch == "Clade_1")
  clade1_df$Neighbor_DusA_bin <- factor(ifelse(clade1_df$Neighbor_DusA == "dusA", 1, 0))
  
  motif_list <- names(motif_colors)
  
  # Standard Logistic Regression (GLM)
  results_glm <- lapply(motif_list, function(m) {
    formula_str <- paste0("Neighbor_DusA_bin ~ `", m, "`")
    model <- glm(as.formula(formula_str), data = clade1_df, family = binomial)
    coef_sum <- summary(model)$coefficients
    
    if (nrow(coef_sum) >= 2) {
      OR <- exp(coef_sum[2,1])
      CI_low <- exp(coef_sum[2,1] - 1.96 * coef_sum[2,2])
      CI_high <- exp(coef_sum[2,1] + 1.96 * coef_sum[2,2])
      p_value <- coef_sum[2,4]
    } else {
      OR <- CI_low <- CI_high <- p_value <- NA
    }
    data.frame(motif = m, OR = OR, CI_low = CI_low, CI_high = CI_high, p_value = p_value)
  }) %>% bind_rows() %>% filter(!is.na(p_value))
  results_glm$FDR <- p.adjust(results_glm$p_value, method = "fdr")
  
  # Generate Publication-Quality Forest Plot for Significantly Correlated Motifs
  sig_results <- results_glm %>% filter(FDR < 0.05)
  sig_results$motif <- factor(sig_results$motif, levels = rev(paste0("Motif-", 1:12)))
  
  forest_plot <- ggplot(sig_results, aes(x = OR, y = motif, color = motif)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "black", linewidth = 1) +
    geom_point(size = 4) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.25, linewidth = 1.1) +
    geom_text(
      aes(label = paste0("FDR = ", scientific(FDR, digits = 2))),
      vjust = -1.2, hjust = 0.6, size = 5, color = "gray30", family = "TimesNewRoman"
    ) +
    scale_color_manual(values = motif_colors) +
    scale_x_log10() +
    labs(x = "Odds Ratio (log scale)", y = "Motif") +
    ggtitle("dusA-specific Directionality") +
    theme_minimal(base_family = "TimesNewRoman") +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_text(size = 16),
      axis.text.y  = element_text(size = 16, color = "black"),
      axis.text.x  = element_text(size = 16, color = "black"),
      axis.ticks   = element_line(linewidth = 1),
      plot.title   = element_text(size = 16, face = "bold"),
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      plot.margin  = margin(t = 50, r = 10, b = 10, l = 10)
    )
  
  CairoPDF(file.path(RESULTS_DIR, "forest_dusA_sigmotifs.pdf"), width = 5, height = 4)
  print(forest_plot)
  dev.off()
} else {
  message("Warning: Int_Motif.xlsx missing. Skipping logistic regression analysis.")
}

# ------------------------------------------------------------------------------
# 4. Taxonomic Composition Analysis by Stratified Subgroups
# ------------------------------------------------------------------------------
message("[3/6] Stratifying subgroups and parsing taxonomic relative abundance...")

tax_file_path <- file.path(DATA_DIR, "Int_data_example.xlsx")
if (file.exists(tax_file_path)) {
  full_tax_df <- read.xlsx(tax_file_path)
  
  dusA_df <- full_tax_df %>%
    filter(Neighbor_DusA == "dusA") %>%
    mutate(
      Subgroup = case_when(
        `Motif-8` == 1 & `Motif-5` == 0 ~ "Subgroup 1",
        `Motif-7` == 1 & `Motif-5` == 0 ~ "Subgroup 2",
        `Motif-5` == 1 ~ "Subgroup 3",
        `Motif-11` == 1 & `Motif-7` == 0 & `Motif-8` == 0 & `Motif-5` == 0 ~ "Subgroup 4",
        TRUE ~ "Other"
      )
    )
  
  # Calculate relative abundance and pool low-abundance genera into 'Others'
  df_plot <- dusA_df %>%
    filter(Subgroup != "Other" & !is.na(Subgroup)) %>%
    group_by(Subgroup, genus) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(Subgroup) %>%
    mutate(total = sum(n), pct = round(n / total * 100, 1)) %>%
    arrange(desc(pct)) %>%
    mutate(rank = row_number()) %>%
    group_by(Subgroup) %>%
    mutate(genus_label = ifelse(rank <= 3, genus, "Others")) %>%
    ungroup() %>%
    group_by(Subgroup, genus_label) %>%
    summarise(pct = sum(pct), .groups = "drop") %>%
    group_by(Subgroup) %>%
    arrange(desc(pct), .by_group = TRUE) %>%
    ungroup()
  
  # Establish strict factor levels for categorical sorting
  genus_levels <- c(setdiff(unique(df_plot$genus_label), "Others"), "Others")
  subgroup_levels <- rev(paste0("Subgroup ", 1:4))
  
  df_plot <- df_plot %>%
    mutate(genus_label = factor(genus_label, levels = genus_levels),
           Subgroup    = factor(Subgroup, levels = subgroup_levels))
  
  # Palette building for stacked bar plot
  palette_base <- c("#F0C6C3FF", "#DF91A3FF", "#D46780FF", "#A8DBD9FF", "#85C4C9FF", 
                    "#68ABB8FF", "#D0D3A2FF", "#A3AD62FF", "#798234FF", "#FFC680FF", 
                    "#FFB178FF", "#DB8872FF", "#D4D9DDFF")
  genus_colors <- setNames(palette_base[seq_along(genus_levels)], genus_levels)
  
  # Plot A: Horizontal Stacked Bar Chart for Taxonomic Profiles
  p_tax <- ggplot(df_plot, aes(x = Subgroup, y = pct, fill = genus_label)) +
    geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = paste0(pct, "%")), position = position_stack(vjust = 0.5, reverse = TRUE), 
              size = 5, color = "black") +
    scale_fill_manual(values = genus_colors) +
    coord_flip() +
    theme_minimal(base_size = 15) +  
    labs(x = NULL, y = "Relative Abundance (%)", fill = "Genus", title = "Genus Composition by Subgroup") +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 16, face = "bold"),
      axis.title = element_text(size = 16, face = "bold"),
      legend.title = element_text(size = 16, face = "bold"),
      legend.text = element_text(size = 15, face = "italic"),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.position = "top"
    )
  
  CairoPDF(file.path(RESULTS_DIR, "Genus_Subgroup_Distribution.pdf"), width = 10, height = 4)
  print(p_tax)
  dev.off()
  
  # Plot B: Subgroup Sample Count Line Plot
  plot_counts <- dusA_df %>%
    filter(Subgroup %in% paste0("Subgroup ", 1:4)) %>%
    count(Subgroup) %>%
    mutate(Subgroup = factor(Subgroup, levels = paste0("Subgroup ", 1:4)))
  
  p_line <- ggplot(plot_counts, aes(x = Subgroup, y = n, group = 1)) +
    geom_line(color = "grey", linewidth = 1.2) +
    geom_point(color = "black", fill = "black", size = 5, shape = 16) +
    geom_text(aes(label = n), vjust = -1, size = 15) + 
    labs(x = "Subgroup", y = "Count") +
    theme_minimal() +
    theme(
      text = element_text(size = 14),
      panel.grid   = element_blank(),
      panel.border = element_blank(),
      axis.line    = element_line(color = "black"),
      axis.ticks   = element_line(color = "black"),
      axis.text    = element_text(color = "black", size = 12),
      axis.title   = element_text(size = 14)
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))
  
  ggsave(file.path(RESULTS_DIR, "subgroup_sample_counts.pdf"), p_line, width = 6, height = 6, device = "pdf")
} else {
  message("Warning: Int_Motif_All_tax_attR.xlsx missing. Skipping taxonomic profiling.")
}

# ------------------------------------------------------------------------------
# 5. Multivariate PERMANOVA & Individual PCA: attR Sequences vs Motifs
# ------------------------------------------------------------------------------
message("[4/6] Commencing k-mer calculation and PERMANOVA analysis...")

seq_file_path <- file.path(DATA_DIR, "Int_data_example.xlsx")
if (file.exists(seq_file_path)) {
  full_seq_df <- read.xlsx(seq_file_path)
  
  df_dusA_seq <- full_seq_df %>%
    filter(Neighbor_DusA == "dusA") %>%
    select(protein_id, starts_with("Motif-"), attR_sequence)
  
  # Numerical transformation of sequence data using trinucleotide frequencies (3-mers)
  attR_dna <- DNAStringSet(df_dusA_seq$attR_sequence)
  kmer_matrix <- oligonucleotideFrequency(attR_dna, width = 3)
  
  # Multivariate Permutational ANOVA (PERMANOVA via adonis2)
  motif_names <- paste0("Motif-", 1:12)
  permanova_list <- list()
  
  for (m in motif_names) {
    group_var <- df_dusA_seq[[m]]
    if (length(unique(group_var)) < 2) next
    permanova_list[[m]] <- adonis2(kmer_matrix ~ group_var)
  }
  
  summary_permanova <- tibble(
    motif   = names(permanova_list),
    p_value = sapply(permanova_list, function(x) x$`Pr(>F)`[1]),
    R2      = sapply(permanova_list, function(x) x$R2[1])
  ) %>% arrange(desc(R2), p_value)
  
  print(summary_permanova)
  
  # Dimensionality Reduction: Principal Component Analysis (PCA)
  kmer_filtered <- kmer_matrix[, apply(kmer_matrix, 2, var) > 0]
  pca_res <- prcomp(kmer_filtered, scale. = TRUE)
  pca_df <- as.data.frame(pca_res$x[, 1:2])
  pca_df$sample_id <- rownames(pca_df)
  
  # Mass Production of Individual PCA Plots Overlaying Ellipses
  plot_list_individual <- list()
  for (m in summary_permanova$motif) {
    group_var <- df_dusA_seq[[m]]
    sample_colors <- ifelse(group_var == 1, motif_colors[m], absent_color)
    r2_val <- summary_permanova %>% filter(motif == !!m) %>% pull(R2)
    p_val  <- summary_permanova %>% filter(motif == !!m) %>% pull(p_value)
    
    plot_df_ind <- pca_df %>% mutate(group = factor(group_var), col = sample_colors)
    
    p_ind <- ggplot(plot_df_ind, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = col), size = 2, alpha = 0.8) +
      scale_color_identity()
    
    for (g in unique(plot_df_ind$group)) {
      df_sub <- subset(plot_df_ind, group == g)
      if (nrow(df_sub) >= 3 && var(df_sub$PC1) > 0 && var(df_sub$PC2) > 0) {
        p_ind <- p_ind + stat_ellipse(data = df_sub, aes(x = PC1, y = PC2),
                                      color = ifelse(g == 1, motif_colors[m], absent_color),
                                      level = 0.95, linetype = 2, linewidth = 0.8, alpha = 0.6)
      } else {
        p_ind <- p_ind + annotate("path",
                                  x = mean(df_sub$PC1) + 0.1 * cos(seq(0, 2*pi, length.out = 100)),
                                  y = mean(df_sub$PC2) + 0.1 * sin(seq(0, 2*pi, length.out = 100)),
                                  color = ifelse(g == 1, motif_colors[m], absent_color),
                                  linetype = 2, linewidth = 0.8, alpha = 0.6)
      }
    }
    
    p_ind <- p_ind +
      labs(
        title = paste0(m, " (R²=", round(r2_val,3), ", p=", signif(p_val,3), ")"),
        x = paste0("PC1 (", round(100*summary(pca_res)$importance[2,1],1), "%)"),
        y = paste0("PC2 (", round(100*summary(pca_res)$importance[2,2],1), "%)")
      ) +
      theme_classic(base_size = 12) +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    plot_list_individual[[m]] <- p_ind
  }
  
  combined_pca_plot <- gridExtra::arrangeGrob(grobs = plot_list_individual, ncol = 3)
  CairoPDF(file.path(RESULTS_DIR, "motif_attR_PCA_all.pdf"), width = 12, height = 10)
  grid.draw(combined_pca_plot)
  dev.off()
  
  # ----------------------------------------------------------------------------
  # 6. Integrated Visualizations: Combined PCA with Marginal Ridge Densities
  # ----------------------------------------------------------------------------
  message("[5/6] Generating main combined PCA plot with marginal ridge tracks...")
  
  expl_var <- summary(pca_res)$importance[2, 1:2]
  pca_df_shared <- as.data.frame(pca_res$x[, 1:2])
  colnames(pca_df_shared) <- c("PC1", "PC2")
  
  pca_df_shared <- pca_df_shared %>%
    mutate(`Motif-8` = df_dusA_seq[["Motif-8"]],
           `Motif-7` = df_dusA_seq[["Motif-7"]],
           `Motif-5` = df_dusA_seq[["Motif-5"]])
  
  plot_df_long <- pca_df_shared %>%
    pivot_longer(cols = c("Motif-8", "Motif-7", "Motif-5"), names_to = "Motif", values_to = "Present") %>%
    filter(Present == 1)
  
  target_colors <- c("Motif-8" = "#da4453", "Motif-7" = "#3bb0d6", "Motif-5" = "#8bc163")
  centroids <- plot_df_long %>% group_by(Motif) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
  
  # Core Scatter and Ellipse Plot
  p_main <- ggplot() +
    geom_point(data = pca_df_shared, aes(x = PC1, y = PC2), color = "grey80", size = 2, alpha = 0.6) +
    geom_point(data = plot_df_long, aes(x = PC1, y = PC2, color = Motif), size = 2, alpha = 0.8) +
    stat_ellipse(data = plot_df_long, aes(x = PC1, y = PC2, fill = Motif), geom = "polygon", type = "t", level = 0.95, alpha = 0.2, color = NA) +
    stat_ellipse(data = plot_df_long, aes(x = PC1, y = PC2, color = Motif), type = "t", level = 0.95, linetype = 2, linewidth = 0.8) +
    geom_segment(data = centroids, aes(x = 0, y = 0, xend = PC1, yend = PC2), arrow = arrow(length = unit(0.25,"cm"), type="closed"), color = "black", linewidth = 1) +
    scale_color_manual(values = target_colors) +
    scale_fill_manual(values = target_colors) +
    scale_y_continuous(limits = c(-9, 10)) +
    labs(x = paste0("PC1 (", round(expl_var[1]*100, 1), "%)"), y = paste0("PC2 (", round(expl_var[2]*100, 1), "%)")) +
    theme_classic(base_size = 20) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      axis.line    = element_line(linewidth = 0.7),
      axis.ticks   = element_line(linewidth = 1),
      axis.text    = element_text(size = 22),
      axis.title   = element_text(size = 25),
      legend.position = "none"
    )
  
  # Top Marginal Density Graph
  p_top <- ggplot(plot_df_long, aes(x = PC1, y = Motif, fill = Motif)) +
    geom_density_ridges(alpha = 0.5, scale = 1.2, rel_min_height = 0.01, linewidth = 1) +
    scale_fill_manual(values = target_colors) +
    theme(legend.position = "none")
  
  # Right Marginal Density Graph
  p_right <- ggplot(plot_df_long, aes(x = PC2, y = Motif, fill = Motif)) +
    geom_density_ridges(alpha = 0.5, scale = 1.2, rel_min_height = 0.01, linewidth = 1) +
    scale_fill_manual(values = target_colors) +
    theme(legend.position = "none") +
    coord_flip()
    
  
  # Layout Assembly via cowplot
  final_composite_plot <- plot_grid(
    p_top, NULL,
    p_main, p_right,
    ncol = 2, nrow = 2,
    rel_heights = c(0.25, 1), rel_widths = c(1, 0.3)
  )
  
  # Output Final Combined High-Resolution Figure
  message("[6/6] Writing final integrated plots to disk...")
  CairoPDF(file.path(RESULTS_DIR, "PCA_Marginal_Ridges_Composite.pdf"), width = 10, height = 10)
  grid.draw(final_composite_plot)
  dev.off()
} else {
  message("Warning: Int_Motif_All_tax_attRseq.xlsx missing. Skipping multivariate sequence analysis.")
}

message("Pipeline successfully executed. All artifacts exported to: ", RESULTS_DIR)
# ==============================================================================
# End of Script
# ==============================================================================