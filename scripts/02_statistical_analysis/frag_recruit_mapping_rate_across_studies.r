#!/usr/bin/env Rscript

# Title: Compare Read Mapping Rates Across Studies
# Purpose: Compares read mapping rates across different genome collections and studies
#          using Games-Howell and Tukey post-hoc tests to identify significant differences.
# 
# Input: 
#   - ../../metadata/metag_metat_sag_v4.csv: Table containing metagenome metadata.
#     Required columns: run_accessions, group, light_avail, depth_group, ocean_province
#   - ../../{result_path}/{dataset}/stats/n_mapped_read.csv: Mapping counts.
#   - ../../{result_path}/{dataset}/stats/n_total_read.csv: Total read counts.
#   - ../../metadata/metag_to_collect/acinas_malaspina_particle.csv: Metadata for Malaspina samples.
# 
# Output:
#   - between_datasets/v4/games_gt_gd_sunlit_dark_frag_recru_depth.csv: Stats by depth.
#   - between_datasets/v4/games_gt_gd_sunlit_dark_frag_recru_region.csv: Stats by region.
#   - between_datasets/v4/box_orig_dataset.pdf: Visualization of mapping rates by dataset.
#
# Usage: 
#   Rscript frag_recruit_mapping_rate_across_studies.r

library(tidyverse)
library(rstatix)

setwd("/mnt/scgc/stepanauskas_nfs/projects/gorg-dark/frag_recruit/")

metadata <- read_csv("metadata/metag_metat_sag_v4.csv") %>%
    mutate(run_accessions = str_replace_all(
        run_accessions, "\\s", ""
    ))

get_n_read <- function(path) {

    files <- list.files(path = {{path}},
        pattern = "n_mapped_read.csv|n_total_read.csv",
        full.names = TRUE,
        recursive = TRUE)

    file_list <- list()

    for(i in files) {
        file_list[[i]] <- read_csv(i) %>%
        mutate(
            dataset = str_replace(i,
                "^.*/(.*)/stats.*$", "\\1"))
    }

    combined_mapped <- file_list %>%
        bind_rows() %>%
        filter(is.na(n_total_reads)) %>%
        select(-n_total_reads) %>%
        mutate(
            run_accessions = str_replace(run_accessions,
                "_wo_Regions.*", ""),
            run_accessions = str_replace(run_accessions,
                "^(FK21_\\d+)_.*$", "\\1"),
            )

    combined_total <- file_list %>%
        bind_rows() %>%
        filter(!is.na(n_total_reads)) %>%
        select(-n_mapped_reads)

    map_rate_metadata <- combined_mapped %>%
        mutate(
            mapping_rate = n_mapped_reads / combined_total$n_total_reads) %>%
        left_join(metadata, by = "run_accessions") %>%
        arrange(desc(group)) %>%
        select(-group) %>%
        distinct(
            run_accessions, dataset, .keep_all = TRUE) %>% 
    
    return(map_rate_metadata)

}


combined_map_rate_metadata <- bind_rows(
    get_n_read("result_4_local_dark"),
    get_n_read("result_4_sra_dark")
    ) %>%
    filter(
        (is.na(depth_group) | depth_group != "epi") &
        (is.na(light_avail) | light_avail != "light")
        ) %>%
    distinct(run_accessions, dataset, .keep_all = TRUE) %>% 
    mutate(
        depth_group = str_replace(depth_group, "epi", "EPI"),
        depth_group = str_replace(depth_group, "meso", "MES"),
        depth_group = str_replace(depth_group, "bathy", "BAT"),
        depth_group = str_replace(depth_group, "abysso", "ABY"),
        depth_group = str_replace(depth_group, "hadal", "HAD"),
        depth_group = ifelse(is.na(depth_group), "Special", depth_group),
        depth_group = factor(depth_group, levels = c("EPI", "MES", "BAT", "ABY", "HAD", "Special")))


# Check whether omd_m_dark has better pa-fraction representation than gorg-dark?
malaspina_acc <- read_csv(
    "metadata/metag_to_collect/acinas_malaspina_particle.csv") %>%
    mutate(
        pa_fl = ifelse(`filter size (μm)` == 0.8,
            "PA", "FL")) %>%
    select(run_accessions = ENA_Run_Accession_ID, pa_fl)

mapping_rate_pafl <- combined_map_rate_metadata %>% 
    left_join(malaspina_acc, by = 'run_accessions') %>% 
    filter(!is.na(pa_fl))

########################
### statistical test ###
########################

# logit transformation: mapping rate
combined_map_rate_metadata$dataset <- factor(combined_map_rate_metadata$dataset)
combined_map_rate_metadata$depth_group <- factor(combined_map_rate_metadata$depth_group)
combined_map_rate_metadata$ocean_province <- factor(combined_map_rate_metadata$ocean_province)

# logit transformation on proportions

# before the transformation: add the 0.01*(the smallest non-zero proportions) to all proportions
col <- combined_map_rate_metadata$mapping_rate

combined_map_rate_metadata$proportion_non_zero <-
    col + (0.01 * min(col[col > 0])) 

logitTransform <- function(p) { log(p/(1-p)) }

df_logit <- combined_map_rate_metadata %>%
    mutate(logit_rate = logitTransform(proportion_non_zero))

# filter out groups without enough duplications
df_logit_no_duplic_depth_group <- df_logit %>% 
    group_by(depth_group) %>% 
    count(dataset) %>% 
    filter(n < 5)

df_logit_no_duplic_ocean_province <- df_logit %>% 
    group_by(ocean_province) %>% 
    count(dataset) %>% 
    filter(n < 5)

# games-howell test
games_gt_gd_sunlit_dark_frag_recru_depth <- df_logit %>%
    anti_join(df_logit_no_duplic_depth_group, by = "depth_group") %>% 
    filter(!is.na(depth_group)) %>% # exclude ross, baltic, and black
    group_by(depth_group) %>% 
    games_howell_test(
        logit_rate ~ dataset, conf.level = 0.95, detailed = TRUE)

games_gt_gd_sunlit_dark_frag_recru_region <- df_logit %>%
    anti_join(df_logit_no_duplic_ocean_province, by = "ocean_province") %>% 
    filter(!is.na(ocean_province)) %>% # exclude ross, baltic, and black
    group_by(ocean_province) %>% 
    games_howell_test(
        logit_rate ~ dataset, conf.level = 0.95, detailed = TRUE)

write.csv(
    games_gt_gd_sunlit_dark_frag_recru_depth,
    "between_datasets/v4/games_gt_gd_sunlit_dark_frag_recru_depth.csv")

write.csv(
    games_gt_gd_sunlit_dark_frag_recru_region,
    "between_datasets/v4/games_gt_gd_sunlit_dark_frag_recru_region.csv")

games_pafl <- mapping_rate_pafl %>% 
    group_by(pa_fl) %>% 
    games_howell_test(
        mapping_rate ~ dataset, conf.level = 0.95, detailed = TRUE)

write.csv(
    games_pafl,
    "between_datasets/v4/games_pafl_across_studies.csv")


#################
### box plots ###
#################

combined_map_rate_metadata <- combined_map_rate_metadata %>% 
    filter(dataset != "outside_omd_mags") %>% 
    filter(dataset != "gorg_v4_omd")

mapping_rate_pafl <- mapping_rate_pafl %>% 
    filter(dataset != "gorg_v4_omd")

combined_map_rate_metadata$dataset <- factor(
    combined_map_rate_metadata$dataset, levels = c(
        "gorg_v4_concat", "omd_m_dark", "gorg_v4_omd_dark",
        "outside_acinas_2020", "outside_gorg_tropics"))

mapping_rate_pafl$dataset <- factor(
    mapping_rate_pafl$dataset, levels = c(
        "gorg_v4_concat", "omd_m_dark", "outside_omd_mags",
        "gorg_v4_omd_dark", "outside_acinas_2020", "outside_gorg_tropics"))

combined_map_rate_metadata %>% 
    ggplot(aes(x=dataset, y=mapping_rate, fill=dataset)) +
        geom_boxplot(outlier.shape=NA) +
        xlab("") +
        theme_classic() +
        theme(axis.text.x=element_text(angle=45, vjust=1, hjust=1))

ggsave("between_datasets/v4/box_orig_dataset.pdf",
    device="pdf", height=5, width=5)

combined_map_rate_metadata %>% 
    anti_join(df_logit_no_duplic_ocean_province, by = "ocean_province") %>% 
    ggplot(aes(x=ocean_province, y=mapping_rate, fill=dataset)) +
        geom_boxplot(outlier.shape=NA) +
        xlab("") +
        theme_classic() +
        theme(axis.text.x=element_text(angle=45, vjust=1, hjust=1))

ggsave("between_datasets/v4/box_orig_ocean_province.pdf",
    device="pdf", height=5, width=8)

combined_map_rate_metadata %>% 
    anti_join(df_logit_no_duplic_depth_group, by = "depth_group") %>% 
    ggplot(aes(x=depth_group, y=mapping_rate, fill=dataset)) +
        geom_boxplot(outlier.shape=NA) +
        xlab("") +
        theme_classic() +
        theme(axis.text.x=element_text(angle=45, vjust=1, hjust=1))

ggsave("between_datasets/v4/box_orig_depth_group.pdf",
    device="pdf", height=5, width=8)

mapping_rate_pafl %>% 
    ggplot(aes(x=pa_fl, y=mapping_rate, fill=dataset)) +
        geom_boxplot(outlier.shape=NA) +
        xlab("") +
        theme_classic() +
        theme(axis.text.x=element_text(angle=45, vjust=1, hjust=1))

ggsave("between_datasets/v4/box_orig_pafl.pdf",
    device="pdf", height=5, width=8)
