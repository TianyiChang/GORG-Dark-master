#!/usr/bin/env Rscript

# Title: Statistical Prediction of SAG Depth Niche
# Purpose: Predicts the depth layer preference for individual SAGs using the Games-Howell test
#          based on normalized abundance data across metagenomes from different depth layers.
# 
# Input: 
#   - ../../sag_abund_metag/norm_abund_dark_collab_metag_gdv3.csv: Normalized SAG abundance table.
#     Required columns: run_accessions, sag, mapped_count_perMread_perMbp
#   - ../../metadata/metag_metat_sag_v3.csv: Metagenome metadata.
#     Required columns: run_accessions, depth_group, ocean_province
# 
# Output:
#   - sag_depth_region_preference/depth_niche_stats.csv: Full statistical results of Games-Howell tests.
#   - sag_depth_region_preference/depth_niche_summary.csv: Summary of assigned depth niches.
#
# Usage: 
#   Rscript frag_recruit_stats_depth_layer_indiv_sags.r [depth|region]

library(tidyverse)
library(rstatix)

# --- 1. Settings and Data Loading ---
# Re-indexed paths to be relative
input_abund <- "../../sag_abund_metag/norm_abund_dark_collab_metag_gdv3.csv"
input_metadata <- "../../metadata/metag_metat_sag_v3.csv"
output_dir <- "sag_depth_region_preference"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

sag_norm_abund <- read_csv(input_abund)
metag_metadata <- read_csv(input_metadata)

# --- 2. Data Preparation ---
metag_depth <- metag_metadata %>% 
    filter(!is.na(run_accessions)) %>% 
    distinct(run_accessions, depth_group)

metag_region <- metag_metadata %>% 
    filter(!is.na(run_accessions)) %>% 
    distinct(run_accessions, ocean_province)

# Helper function to join abundance and metadata with consistent run names
join_norm_abund_and_metadata_var <- function(metadata_var){
    sag_norm_abund %>% 
        mutate(run_accessions = str_remove(
            run_accessions, "_S\\d{2}_HB27filtered")
            ) %>% # remove suffix for HB27filtered metag to be consistent with metag_metadata
        left_join({metadata_var}, by = "run_accessions")
}

sag_norm_abund_depth <- join_norm_abund_and_metadata_var(metag_depth)
sag_norm_abund_region <- join_norm_abund_and_metadata_var(metag_region)

# --- 3. Sanity Check for Missing Info ---
run_lack_depth <- filter(sag_norm_abund_depth, is.na(depth_group)) %>% 
    distinct(run_accessions)

# Special cases: Black Sea, Ross Ice Shelf, Baltic Sea often lack standard depth layers
run_lack_depth_metadata <- filter(metag_metadata, run_accessions %in% run_lack_depth$run_accessions)

# --- 4. Games-Howell Test to Predict Depth Layer ---
# Filter out epipelagic zone if requested
# pass: All metag from 'Black Sea', "Ross Ice Shelf", and "Baltic Sea" lack depth layer info
filter(metag_metadata, ocean_province %in% c("Black Sea", "Ross Ice Shelf", "Baltic Sea"))

# pass: No metag in norm_abund df is missing from the metag_metadata
metag_missing_from_metag_metadata <- filter(run_lack_depth_in_sag_norm_abund_depth, !run_accessions %in% metag_metadata$run_accessions)

#===========================================================#
##  Games-Howell test to predict depth layer of indiv SAGs ##
#===========================================================#
sag_norm_abund_depth_no_epi <- sag_norm_abund_depth %>% 
    filter(depth_group != "epi")

sag_norm_abund_region_no_epi <- sag_norm_abund_region %>% 
    semi_join(sag_norm_abund_depth_no_epi, by = "sag")

sag_norm_abund_no_na_depth <- sag_norm_abund_depth_no_epi %>% 
    filter(!is.na(depth_group))

run_games_howell <- function(df, yvar, condition, stats_out, summary_out){

    sags_w_no_reads_mapped <- {{df}} %>%
        group_by(sag) %>%
        summarise(n=sum(mapped_count_perMread_perMbp)) %>%
        ungroup() %>%
        filter(n == "0")

    df_processed <- df %>%
        anti_join(sags_w_no_reads_mapped, by = "sag") %>% # for the test to perform properly, remove zero y-values
        mutate(
            sag = as.factor(sag),
            {{yvar}} := as.factor({{yvar}}),
            mapped_n_dummy =
                mapped_count_perMread_perMbp +
                rnorm(length(mapped_count_perMread_perMbp), 0.005, 0.00001) # for the test to perform properly, adding a varied small value to each row
            )
    
    #! noted: estimate = group2 - group1
    #! noted: using pvalue cutoff 0.05 to be consistent with 'frag_recruit_particle_vs_fl.r'
    if({{condition}} == "depth"){
        games_howell_summary <- df_processed %>%
            group_by(sag) %>%
            games_howell_test(mapped_n_dummy ~ depth_group, conf.level = 0.95, detailed = TRUE) %>%
            left_join(df_processed, by = "sag")
    } else if ({{condition}} == "region") {
        games_howell_summary <- df_processed %>%
            group_by(sag) %>%
            games_howell_test(mapped_n_dummy ~ ocean_province, conf.level = 0.95, detailed = TRUE) %>%
            left_join(df_processed, by = "sag")
    } else {
       print("Condition is not existed")
    }

    games_howell_signf <- games_howell_summary %>% 
        filter(p.adj < 0.05) %>% 
        # specify child and parent based on estimate
        group_by(sag) %>% 
        mutate(
            child = ifelse(estimate > 0, group1, group2),
            parent = ifelse(estimate > 0, group2, group1)
        ) %>% 
        ungroup()

    games_howell_signf_parent <- games_howell_signf %>% 
        distinct(sag, parent)

    games_howell_signf_child <- games_howell_signf %>% 
        distinct(sag, child)

    # To find the highest hierarchy of depth/region, the parent should not be found in child
    major_group_assigned <- games_howell_signf_child %>% 
        left_join(games_howell_signf_parent, by = "sag") %>% 
        group_by(sag) %>% 
        filter(!parent %in% child) %>% 
        distinct(sag, parent) %>% 
        mutate(multiple_major_group = ifelse(
                n() > 1, "yes", "no"))        
    
    # sort the groups
    if({{condition}} == "depth"){
        major_group_sorted <- major_group_assigned %>% 
            mutate(
                parent = factor(parent, levels = c(
                    "meso", "bathy", "abysso", "hadal"))
            ) %>% 
            arrange(parent)
    } else if ({{condition}} == "region") {
        major_group_sorted <- major_group_assigned %>% 
            mutate(
                parent = factor(parent, levels = c(
                    "North Pacific Ocean", "South Pacific Ocean",
                    "North Atlantic Ocean", "South Atlantic Ocean",
                    "Indian Ocean", "Arctic Ocean",
                    "Southern Ocean", "Ross Ice Shelf",
                    "Mediterranean Sean", "Red Sea",
                    "Baltic Sea", "Black Sea"
                    )) # sort the depth layer
            ) %>% 
            arrange(parent)
    } else {
       print("Condition is not existed")
    }

    major_group_4_indiv_sags <- major_group_sorted %>% 
        # combine multiple main groups
        mutate(major_group_index = str_c(
            "major_group_", c(1:n())
        )) %>% 
        ungroup() %>% 
        pivot_wider(
            names_from = major_group_index,
            values_from = parent
            ) %>% 
        unite(major_group, starts_with("major_group_"), remove = TRUE, sep = " - ") %>% 
        select(sag, major_group, multiple_major_group) %>% 
        mutate(major_group = str_remove(major_group, " - NA -.*| - NA$"))

    # export final results
    write.csv(games_howell_summary, str_c("sag_depth_region_preference/", {{stats_out}}))
    write_csv(major_group_4_indiv_sags, str_c("sag_depth_region_preference/", {{summary_out}}))

    # return(
    #     df_list = list(
    #         games_howell_summary = games_howell_summary,
    #         major_depth_4_indiv_sags = major_depth_4_indiv_sags
    #     )
    # )

}

run_games_howell(
    sag_norm_abund_no_na_depth, depth_group,
    "depth", "sag_depth_games_howell_summary.csv",
    "major_depth_4_indiv_sags.csv"
    )

run_games_howell(
    sag_norm_abund_region_no_epi, ocean_province,
    "region", "sag_region_games_howell_summary.csv",
    "major_region_4_indiv_sags.csv"
    )
