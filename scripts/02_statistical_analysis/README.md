# Statistical Analysis Scripts

This directory contains scripts for statistical analysis of fragment recruitment results. These scripts should be run after the fragment recruitment workflows have completed successfully.

## Scripts

### Depth and Niche Analysis
- [`frag_recruit_stats_depth_layer_indiv_sags.r`](frag_recruit_stats_depth_layer_indiv_sags.r) - Statistical analysis to assign depth niche preferences to individual SAGs
- [`sunlit_dark_stats_depth_layer_indiv_sags.r`](sunlit_dark_stats_depth_layer_indiv_sags.r) - Depth analysis specifically for sunlit vs dark ocean comparison

### Abundance and Normalization
- [`frag_recruit_sag_norm_abund.r`](frag_recruit_sag_norm_abund.r) - Normalizes SAG abundance data across samples
- [`sunlit_dark_sag_norm_abund.r`](sunlit_dark_sag_norm_abund.r) - Normalization for sunlit vs dark ocean comparison

### Comparative Analysis
- [`frag_recruit_mapping_rate_across_studies.r`](frag_recruit_mapping_rate_across_studies.r) - Compares read mapping rates between different genome collections
- [`frag_recruit_particle_vs_fl.r`](frag_recruit_particle_vs_fl.r) - Statistical analysis to identify SAGs enriched in particle-associated vs free-living size fractions

### Ordination and Clustering
- [`frag_recruit_pcoa.r`](frag_recruit_pcoa.r) - Principal Coordinate Analysis (PCoA) for community composition
- [`sunlit_dark_pcoa.r`](sunlit_dark_pcoa.r) - PCoA analysis for sunlit vs dark ocean comparison
- [`generate_pcoa_plots_sag_abund.r`](generate_pcoa_plots_sag_abund.r) - Generates PCoA plots using normalized SAG abundance data
- [`sunlit_dark_generate_pcoa_plots_sag_abund.r`](sunlit_dark_generate_pcoa_plots_sag_abund.r) - PCoA plots for sunlit vs dark comparison

### Taxonomic Analysis
- [`taxa_comp_against_depth.r`](taxa_comp_against_depth.r) - Analyzes taxonomic composition patterns against depth gradients

## Flowchart: Statistical Analysis Workflow

```text
                     [Fragment recruitment outputs]
        (mapping stats, per-SAG counts, coverage tables, metadata)
                                  |
                                  v
                   +-----------------------------+
                   | 1. Normalization of counts |
                   +-----------------------------+
                          |               |
                          v               v
          frag_recruit_sag_norm_abund.r   sunlit_dark_sag_norm_abund.r
                          |               |
                          +-------+-------+
                                  |
                                  v
                   +-----------------------------+
                   | 2. Depth / niche analyses  |
                   +-----------------------------+
                          |               |
                          v               v
  frag_recruit_stats_depth_layer_indiv_sags.r   sunlit_dark_stats_depth_layer_indiv_sags.r
                                  |
                                  v
                       depth_region_preference tables
                                  |
                                  v
                   +-----------------------------+
                   | 3. Ordination (PCoA)       |
                   +-----------------------------+
                          |               |
                          v               v
               frag_recruit_pcoa.r      sunlit_dark_pcoa.r
                          |               |
                          v               v
        generate_pcoa_plots_sag_abund.r   sunlit_dark_generate_pcoa_plots_sag_abund.r
                                  |
                                  v
                          PCoA plots / figures


Optional branches
-----------------

  frag_recruit_mapping_rate_across_studies.r
              |
              v
    Compares mapping rates across genome collections


  frag_recruit_particle_vs_fl.r
              |
              v
    Tests enrichment in particle-associated vs free-living fractions


  taxa_comp_against_depth.r
              |
              v
    Relates taxonomic composition to depth gradients
```

## Usage

### Prerequisites
- Complete fragment recruitment analysis (from `01_fragment_recruitment/`)
- Normalized abundance data in CSV format
- Metadata files for samples and SAGs

### Analysis Workflow
1. **Data Preparation**: Run normalization scripts first
2. **Depth Analysis**: Use depth-specific scripts to assign niche preferences
3. **Comparative Analysis**: Run comparative scripts for cross-study or cross-environment analysis
4. **Ordination**: Generate PCoA plots for community composition visualization
5. **Taxonomic Analysis**: Analyze taxonomic patterns

### Input Files Required
- `sag_abund_metag/norm_abund.csv` - Normalized abundance data
- `metadata/metag_metat_sag_v*.csv` - Sample and SAG metadata
- `sag_depth_region_preference/` - Depth preference data
- `sag_PA_vs_FL/summary/statistics_w_pa_fl.csv` - Particle vs free-living statistics

### Output
- Statistical analysis results in CSV/TSV format
- PCoA coordinates and plots
- Depth niche assignments
- Comparative analysis reports

## Dependencies

- R (>=4.0) with required packages:
  - tidyverse for data manipulation
  - rstatix for statistical tests
  - furrr for parallel processing
  - Additional packages as specified in individual scripts
