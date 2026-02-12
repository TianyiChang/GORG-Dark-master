#!/usr/bin/env Rscript

# Title: Global Map of Recruitment Rates (Pie Charts)
# Purpose: Generates a world map showing mean read mapping rates as pie charts 
#          (mapped vs unmapped) for each geographical cluster.
# 
# Input: 
#   - ../../metadata/metag_metat_sag_v2.csv: Table containing metagenome and SAG metadata.
#     Required columns: run_accessions, group, depth_group, light_avail, latitude, longitude, clust
#   - ../../{result_path}/stats/n_mapped_read.csv: Mapping counts.
#   - ../../{result_path}/stats/n_total_read.csv: Total read counts.
# 
# Output:
#   - ../../fig/mean_mapping_rate_gd_v3.pdf: Global pie chart map (PDF).
#   - ../../calculations/mean_mapping_rate_overall.txt: Summary statistics (text).
#   - ../../tables/mean_mapping_rate_by_location.csv: Mean rates by location cluster (CSV).
#   - ../../tables/mapping_rate_all_metag_across_studies.csv: Mapping rates for all dark metagenomes (CSV).
#
# Usage: 
#   Rscript frag_recruit_rate_globe_fig.r

library(tidyverse)
library(rsvg)
library(ggimage)
library(maps)
library(scatterpie)

# --- 1. Settings and Data Loading ---
base_dir <- "/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit"
fig_path <- file.path(base_dir, "fig/")
calc_path <- file.path(base_dir, "calculations/")
table_path <- file.path(base_dir, "tables/")

# Create directories if they don't exist
walk(c(fig_path, calc_path, table_path), ~if(!dir.exists(.x)) dir.create(.x, recursive = TRUE))

metadata <- read_csv(file.path(base_dir, "metadata/metag_metat_sag_v2.csv")) %>%
    mutate(run_accessions = str_replace_all(run_accessions, "\\s", ""))

# --- 2. Filter Metadata ---
metadata_dark_metag <- metadata %>%
    filter(group != "sag" & group != "metat" &
        (is.na(depth_group) | depth_group != "epi")) %>%
    arrange(-metat_same_sample, -metat_same_clust, -surf_same_clust, group) %>%
    distinct(run_accessions, .keep_all = TRUE)

sag_metadata <- metadata %>%
    filter(group == "sag") %>%
    arrange(-metat_same_sample, -metat_same_clust, -surf_same_clust, group)

sag_metadata_by_location <- sag_metadata %>%
    distinct(longitude, latitude, .keep_all = TRUE)

# --- 3. Calculate average mapping rate by location ---
get_mean_mapping_rate_by_clust <- function(PATH, dataset) {
    
    n_mapped_reads <-
        read_csv(str_c
            (base_dir, "/", {{PATH}}, "/stats/n_mapped_read.csv")) %>%
        mutate(
            run_accessions = str_replace(run_accessions,
            "_wo_Regions.*", ""),
            run_accessions = str_replace(run_accessions,
            "^(FK21_\\d+)_.*$", "\\1"),
            )

    n_total_reads <- read_csv(str_c
        (base_dir, "/", {{PATH}}, "/stats/n_total_read.csv")) %>%
        mutate(run_accessions = n_mapped_reads$run_accessions)
        
    map_rate <- n_total_reads %>%
        left_join(n_mapped_reads, by = "run_accessions") %>%
        mutate(
            mapping_rate = n_mapped_reads / n_total_reads,
            n_unmapped_reads = n_total_reads - n_mapped_reads,
            dataset = {{dataset}}
            ) %>%
        left_join(metadata_dark_metag, by = "run_accessions") %>%
        filter(!is.na(latitude) &
            (is.na(light_avail) | light_avail == "dark"))

    mean_mapping_rate_by_clust <- map_rate %>%
        group_by(clust) %>%
        mutate(mean_m_rate = mean(mapping_rate)) %>%
        ungroup() %>%
        distinct(clust, .keep_all = TRUE) %>%
        mutate(
            n_mapped_reads = mean_m_rate,
            n_unmapped_reads = 1 - mean_m_rate
        )
    
    return(
        list(
            mean_mapping_rate_by_clust=mean_mapping_rate_by_clust,
            map_rate=map_rate)
    )

}

sra_metag <- get_mean_mapping_rate_by_clust(
    "result_4_sra_metag/gorg_v3_concat", "GORG-Dark")$mean_mapping_rate_by_clust

collab_metag <- get_mean_mapping_rate_by_clust(
    "result_4_local_metag/gorg_v3_concat", "GORG-Dark")$mean_mapping_rate_by_clust

sag_metadata_by_location <- sag_metadata %>%
    distinct(longitude, latitude, .keep_all =  TRUE)

combined_df <- bind_rows(
    sra_metag, collab_metag
    ) %>%
    rename(
        represt_metag_by_location = run_accessions
    )

# --- 4. Plot world ocean map ---
# read shapefile
fig_path <- c("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/fig/")

pdf(str_c(fig_path, "mean_mapping_rate_gd_v3.pdf"), width=12.5, height=8.25)

    world_map <- map_data('world') %>%
        rename(Longitude = long, Latitude = lat) %>%
        ggplot(aes(Longitude, Latitude)) +
        geom_map(map=map_data('world'), aes(map_id=region), fill="light grey", color="light grey") +
        coord_quickmap() +
        scale_x_continuous(breaks=seq(-180, 180, 60)) +
        scale_y_continuous(breaks=seq(-90, 90, 30)) +
        theme_classic() +
        theme(
            axis.title=element_text(size=18,color='black',face='bold'),
            axis.text=element_text(size=12,color='black',face='bold')
        )

    # add icons representing sampling location
    sag_metadata_by_location$icon <- "boat"

    being_transparent <- function(img) {
        magick::image_fx(img, expression = "0.5*a", channel = "alpha")
    }

    p <- world_map + geom_icon(data=sag_metadata_by_location,
        aes(x=longitude, y=latitude, image=icon),
            size=0.02, asp=2.5, image_fun=being_transparent)

    # add pies
    p + geom_scatterpie(
            aes(x=longitude, y=latitude, r=3),
            data=combined_df,
            cols=c("n_mapped_reads", "n_unmapped_reads"),
            color="black", alpha=0.75
            ) +
            scale_fill_manual(values=c("red", "white"), guide="none")

dev.off()

# --- 5. Export tables and key stats ---
calculation_path <- c("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/calculations/")
table_path <- c("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/tables/")

# calculate the mean
mean_rate <- mean(combined_df$mean_m_rate)
median_rate <- median(combined_df$mean_m_rate)

# create the text with the mean inserted
stats <- str_c(
    "The mean mapping rate normalized by location cluster by GORG-Dark-v3 is ",
    mean_rate, "\n",
    "The median mapping rate normalized by location cluster by GORG-Dark-v3 is ",
    median_rate)

# table for mapping rate of all dark metag
map_rate_all_dark_metag_across_studies <- bind_rows(
    get_mean_mapping_rate_by_clust(
        "result_4_sra_metag/gorg_v3_concat", "GORG-Dark")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_local_metag/gorg_v3_concat", "GORG-Dark")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_sra_metag/outside_omd_mags", "OMD-MAGs")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_local_metag/outside_omd_mags", "OMD-MAGs")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_sra_metag/outside_acinas_2020", "MDeep-MAGs")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_local_metag/outside_acinas_2020", "MDeep-MAGs")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_sra_metag/outside_gorg_tropics", "GORG-Tropics")$map_rate,
    get_mean_mapping_rate_by_clust(
        "result_4_local_metag/outside_gorg_tropics", "GORG-Tropics")$map_rate,
)

# export the results
cat(stats, file = file.path(calc_path, "mean_mapping_rate_overall.txt"))
write_csv(combined_df, file.path(table_path, "mean_mapping_rate_by_location.csv"))
write_csv(map_rate_all_dark_metag_across_studies, file.path(table_path, "mapping_rate_all_metag_across_studies.csv"))
