#!/usr/bin/env Rscript

# Title: Principal Coordinate Analysis (PCoA) of Sunlit and Dark SAG Abundance
# Purpose: Performs PCoA based on Bray-Curtis dissimilarity using normalized abundance of SAGs 
#          (GORG-Dark + GORG-Tropics) across sunlit and dark ocean metagenomes.
# 
# Input: 
#   - sag_abund_metag/norm_abund_sunlit_dark_sra_collab_gd_gt.csv: Normalized SAG abundance table.
#     Required columns: run_accessions, sag, mapped_count_perMread_perMbp
#   - metadata/metag_metat_sag_v3.csv: Metagenome metadata for filtering.
# 
# Output:
#   - pcoa/sunlit_dark_sag_pc1_2_values.csv: PC1 and PC2 coordinates for each SAG.
#   - pcoa/sunlit_dark_relative_eigs.csv: Eigenvalues (explained variance) for the major axes.
#
# Usage: 
#   Rscript sunlit_dark_pcoa.r

library(tidyverse)
library(ape)
library(vegan)

# --- 1. Settings and Data Loading ---
input_abund <- "sag_abund_metag/norm_abund_sunlit_dark_sra_collab_gd_gt.csv"
input_metadata <- "metadata/metag_metat_sag_v3.csv"
output_dir <- "pcoa"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

sag_norm_abund_ori <- read_csv(input_abund)
metag_metadata <- read_csv(input_metadata)

# --- 2. Data Preparation ---
# handle inconsistent run name and select required columns
sag_norm_abund <- sag_norm_abund_ori %>% 
    mutate(run_accessions = str_remove(
        run_accessions, "_S\\d{2}_HB27filtered")
        ) %>% 
    select(sag, run_accessions, mapped_count_perMread_perMbp)

# --- 3. Run PCoA ---
# Identify SAGs with zero abundance across all samples
sag_norm_abund_zero <- sag_norm_abund %>%
    group_by(sag) %>%
    summarise(sum = sum(mapped_count_perMread_perMbp), .groups = "drop") %>%
    filter(sum == 0)

# Prepare non-zero data matrix (rows = SAGs, cols = metagenomes)
non_zero_df <- sag_norm_abund %>%
    anti_join(sag_norm_abund_zero, by = "sag") %>%
    filter(!is.na(mapped_count_perMread_perMbp)) 
    
non_zero_matrix <- non_zero_df %>% 
    pivot_wider(names_from = run_accessions,
        values_from = mapped_count_perMread_perMbp) %>%
    column_to_rownames(var = "sag")

# PCoA using Bray-Curtis distance
message("Calculating PCoA...")
bray_pcoa <- non_zero_matrix %>%
    vegdist(method = "bray") %>%
    pcoa()

# --- 4. Process and Export Results ---
# get eigenvalues
relative_eigs <- tibble(
    relative_eig1 = round(bray_pcoa$values$Relative_eig[1], 2),
    relative_eig2 = round(bray_pcoa$values$Relative_eig[2], 2)
)

# get PC coordinates
pc_1_2 <- bray_pcoa$vectors[,c(1,2)] %>%
    as_tibble()

# combine to get final dataframe
df <- non_zero_df %>%
    distinct(sag) %>%
    mutate(plate = str_replace(sag, "(.*)-.*", "\\1")) 

df_final <- bind_cols(df, pc_1_2) %>% 
    dplyr::rename(PC_1 = Axis.1, PC_2 = Axis.2)

write_csv(df_final, file.path(output_dir, "sunlit_dark_sag_pc1_2_values.csv"))
write_csv(relative_eigs, file.path(output_dir, "sunlit_dark_relative_eigs.csv"))