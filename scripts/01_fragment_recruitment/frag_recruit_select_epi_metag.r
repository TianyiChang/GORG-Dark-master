#!/usr/bin/env Rscript

# Title: Select Representative Epipelagic Metagenomes
# Purpose: Selects a subset of surface (epipelagic) metagenomes by clustering based on geographical coordinates
#          to avoid over-representation of certain locations.
# 
# Input: 
#   - ../../metadata/metag_metat_sag_v4.csv: Table containing metagenome metadata.
#     Required columns: run_accessions, latitude, longitude, depth_group, group, ocean_province
# 
# Output:
#   - ../../metadata/selected_epi_metag_runs.txt: List of selected SRA run accessions (text file, one per line)
#   - ../../metadata/selected_epi_metag.csv: Full metadata table for selected samples (CSV)
#   - ../../fig/map_selected_samples_epi.pdf: (Optional) Map of selected samples
#
# Usage: 
#   Rscript frag_recruit_select_epi_metag.r [any_arg_to_generate_map]

library(tidyverse)
library(rgdal)
library(geosphere)
library(RColorBrewer)

# --- Settings ---
# Note: setwd() removed to make script more portable; relative paths used instead.
input_metadata <- "../../metadata/metag_metat_sag_v4.csv"
output_list <- "../../metadata/selected_epi_metag_runs.txt"
output_csv <- "../../metadata/selected_epi_metag.csv"

# --- 1. Load and Filter Data ---
full_df <- read_csv(input_metadata)

epi_df <- full_df %>%
    filter(depth_group == "epi" &
        (group %in% c("collected", "uncollected")) # include only sra runs
        )

# --- 2. Geographical Clustering ---
# calculate geographical cluster
xy <- SpatialPointsDataFrame(
    matrix(c(epi_df$longitude, epi_df$latitude), ncol = 2), 
    data.frame(ID = seq_along(1:nrow(epi_df))),
    proj4string=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84"))

# use the distm function to generate a geodesic distance matrix in meters
mdist <- distm(xy)

# cluster all points using a hierarchical clustering approach
hc <- hclust(as.dist(mdist), method="complete")

# define the distance threshold, d is meter, (277.8 KM = 150 Nautical Miles)
# 20240401: change to '0', now only derep for longi latitude
d <- 0

# define clusters based on a tree "height" cutoff "d" and add them to the SpDataFrame
epi_df$clust <- cutree(hc, h=d)

# --- 3. Selection ---
epi_selected <- epi_df %>%
    group_by(clust) %>%
    slice_head(n = 1) %>%
    ungroup() %>% 
    # exclude metag from special region where depth layer cannot be defined
    filter(!ocean_province %in% c("Black Sea", "Baltic Sea", "Ross Ice Shelf"))

# --- 4. Export Results ---
write_lines(epi_selected$run_accessions, output_list)
write_csv(epi_selected, output_csv)

# --- 5. Optional Visualization ---
args <- commandArgs(trailingOnly=TRUE)

if(length(args) != 0) {
    print("Generating map of selected samples...")
    
    # Paths for map data - adjusted to be relative or configurable
    # ne_110m_land and graticules are expected in a standard location
    map_data_dir <- "/mnt/scgc/stepanauskas_nfs/simon_lab/tianyi/ocean_map_ggplot"
    
    if (dir.exists(map_data_dir)) {
        old_wd <- getwd()
        setwd(map_data_dir)
        
        wmap <- readOGR(dsn="ne_110m_land", layer="ne_110m_land")
        wmap_df <- fortify(wmap)
        grat <- readOGR("ne_110m_graticules_all", layer="ne_110m_graticules_15") 
        grat_df <- fortify(grat)
        bbox <- readOGR("ne_110m_graticules_all", layer="ne_110m_wgs84_bounding_box") 
        bbox_df<- fortify(bbox)
        
        setwd(old_wd)
        
        theme_opts <- list(theme(panel.grid.minor = element_blank(),
                                panel.grid.major = element_blank(),
                                panel.background = element_blank(),
                                plot.background = element_rect(fill="#e6e8ed"),
                                panel.border = element_blank(),
                                axis.line = element_blank(),
                                axis.text.x = element_blank(),
                                axis.text.y = element_blank(),
                                axis.ticks = element_blank(),
                                axis.title.x = element_blank(),
                                axis.title.y = element_blank(),
                                plot.title = element_text(size=22)))

        plot_map <- function(data_frame) {
            ggplot(bbox_df, aes(long,lat, group=group)) + 
            geom_polygon(fill="white") +
            geom_polygon(data=wmap_df, aes(long,lat, group=group, fill=hole)) + 
            geom_point(data=data_frame, aes(longitude, latitude, shape=NULL,
                fill=NULL, group=NULL, size=NULL, color=ocean_province), alpha=I(8/10)) +
            coord_equal() + 
            theme_opts +
            scale_fill_manual(values=c("black", "white"), guide="none")
        }

        p <- plot_map(epi_selected)
        ggsave("../../fig/map_selected_samples_epi.pdf", plot=p, device="pdf", width=12.5, height=8.25)
    } else {
        warning("Map data directory not found. Skipping map generation.")
    }
} else {
   message("Run with an argument to generate a map (e.g., Rscript script.r --map)")
}