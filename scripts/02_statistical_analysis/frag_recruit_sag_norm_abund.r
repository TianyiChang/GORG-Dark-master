#!/usr/bin/env Rscript

# Title: Normalize SAG Abundance
# Purpose: Calculates normalized abundance of SAGs in metagenomes from fragment recruitment results.
# 
# Input:
#   - Fragment recruitment BAM files: Found in mapping results directories.
#   - ../../{metag_batch}/{ref}/post_qc_summary/metag_post_qc_read.csv: 
#     Table with run_accessions and survived_reads columns for QC filtering.
# 
# Output:
#   - sag_abund_metag/norm_abund.csv: Normalized abundance matrix (SAGs vs metagenomes).
#
# Usage:
#   Rscript frag_recruit_sag_norm_abund.r

library(tidyverse)
library(furrr)
library(Rsamtools)

# --- Settings ---
plan(multicore, workers = 15)
base_dir <- "/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/"
ref_genome_dir <- "gorg_v3_concat"
min_qc_reads <- 1000000

# --- Functions ---

# Function to extract stats from BAM files for a given batch
get_bam_stats <- function(metag_batch) {
    batch_path <- file.path(base_dir, metag_batch, ref_genome_dir, "aln_filter_bam")
    qc_file <- file.path(base_dir, metag_batch, ref_genome_dir, "post_qc_summary/metag_post_qc_read.csv")
    
    if (!dir.exists(batch_path)) {
        warning(paste("Directory not found:", batch_path))
        return(NULL)
    }

    # Helper to get idxstats
    get_idxstats <- function(bamfile) {
        idxstatsBam(bamfile) %>%
        mutate(run_accessions = str_replace(basename(bamfile), ".bam", ""))
    }

    # Load QC filter list
    filter_list <- read_csv(qc_file) %>%
        filter(survived_reads < min_qc_reads)

    # Process BAM files
    bam_files <- list.files(batch_path, pattern = ".bam$", full.names = TRUE)
    
    stats_df <- bam_files %>%
        future_map_dfr(get_idxstats) %>%
        mutate(sag = str_replace(seqnames, "_NODE_.*$", "")) %>%
        group_by(run_accessions, sag) %>%
        summarise(mapped_reads = sum(mapped), .groups = "drop") %>%
        filter(sag != "*") %>%
        anti_join(filter_list, by = "run_accessions")

    return(stats_df)
}

# --- Main Execution ---
message("Processing BAM statistics...")
combined_stats_df <- bind_rows(
    get_bam_stats("result_4_sra_metag"),
    get_bam_stats("result_4_local_metag")
)
    distinct(sag, run_accessions, .keep_all = TRUE)

##################################
#! obtain taxonomy for each SAG ##
##################################

get_taxonomy <- function(file) {
    setwd("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/gtdbtk")
    read_tsv(file) %>%
    select(user_genome, classification) %>%
    mutate(sag = str_replace(user_genome, "_contigs$", ""))
}

sag_classif <- bind_rows(
    get_taxonomy("tkv2_gdv3.ar53.summary.tsv"),
    get_taxonomy("tkv2_gdv3.bac120.summary.tsv")
)

######################################
#! obtain normalized abund per SAG ##
#####################################

# normalizing counts of mapped reads
# the removed sags are not possible surface taxa and lack assembly info

setwd("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/sag_metadata")

stats_df_normalized_count <- read_tsv("gdv3_SAG_summary_20231215.tsv") %>%
    select(sag = SAG, assembly_length) %>%
    right_join(combined_stats_df, by = "sag") %>%
    mutate(mapped_count_perMread_perMbp = 
        1e6 * mapped_reads / assembly_length) %>%
    left_join(sag_classif, by = "sag") %>%
    select(-user_genome) %>%
    filter(sag != "AH-888-F19",
        sag != "AH-988-D20",
        sag != "AM-262-O02")

setwd("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/sag_abund_metag")
write_csv(stats_df_normalized_count, "norm_abund_dark_collab_metag_gdv3.csv")