# Visualization Scripts

This directory contains scripts for creating figures, plots, and visualizations for the GORG-Dark fragment recruitment analysis. These scripts should be run after statistical analysis has been completed.

## Scripts

### Global and Geographic Visualizations
- [`frag_recruit_fig_globe_map.r`](frag_recruit_fig_globe_map.r) - Generates global map visualizations of fragment recruitment patterns
- [`frag_recruit_rate_globe_fig.r`](frag_recruit_rate_globe_fig.r) - Creates global rate visualization figures showing recruitment rates across ocean regions

### Statistical and Comparative Visualizations
- [`frag_recruit_mapping_rate_across_studies.r`](../02_statistical_analysis/frag_recruit_mapping_rate_across_studies.r) - Creates comparative plots of mapping rates between different genome collections
- [`frag_recruit_particle_vs_fl.r`](../02_statistical_analysis/frag_recruit_particle_vs_fl.r) - Generates visualizations for particle-associated vs free-living comparisons

## Flowchart: Visualization Workflow

```text
            [Statistical outputs from 02_statistical_analysis/]
      (depth preferences, mapping rates, PA vs FL stats, metadata)
                               |
                               v
                 +-------------------------------+
                 | 1. Global / geographic maps  |
                 +-------------------------------+
                          |
                          v
                frag_recruit_fig_globe_map.r
                          |
                          v
           Global distribution / presence-absence maps


                 +-------------------------------+
                 | 2. Recruitment rate figures   |
                 +-------------------------------+
                          |
                          v
               frag_recruit_rate_globe_fig.r
                          |
                          v
          Global maps coloured by recruitment rates


```

## Usage

### Prerequisites
- Complete statistical analysis (from `02_statistical_analysis/`)
- Processed data files and statistical results
- Required metadata for geographic mapping

### Visualization Workflow
1. **Global Maps**: Generate global distribution maps using `frag_recruit_fig_globe_map.r`
2. **Rate Figures**: Create recruitment rate visualizations with `frag_recruit_rate_globe_fig.r`
3. **Comparative Plots**: Generate comparative analysis figures for publications

### Input Files Required
- Mapping statistics from fragment recruitment analysis
- Geographic coordinates and metadata
- Statistical analysis results
- Normalized abundance data

### Output
- **Global distribution maps** (`frag_recruit_fig_globe_map.r`):
  - World maps showing read mapping rates for individual metagenomic libraries
  - Color-coded points by ocean depth layer
  - Separate panels for different depth zones (epipelagic, mesopelagic, bathypelagic, abyssopelagic)
  - PDF format for publication quality

- **Recruitment rate figures** (`frag_recruit_rate_globe_fig.r`):
  - Global maps with pie charts showing mapped vs unmapped read proportions
  - Geographical cluster-based visualization
  - Mean recruitment rates by ocean region
  - Summary tables of mapping statistics
  - PDF format for publication quality

- **Comparative analysis plots** (from `02_statistical_analysis/` scripts):
  - Box plots comparing mapping rates across genome collections
  - Particle-associated vs free-living enrichment visualizations
  - PCoA plots of SAG community structure
  - Taxonomic composition bar charts by depth niche

## Dependencies

- R (>=4.0) with required packages:
  - ggplot2 for data visualization
  - maps for geographic data
  - scatterpie for pie charts on maps
  - rcolorbrewer for color palettes
  - scales for axis formatting
  - ggimage for image plotting
  - Additional packages as specified in individual scripts

### Output Formats
- PDF for vector graphics