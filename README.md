# Fragment Recruitment Analysis Pipelines for GORG-Dark

## Overview
This is the fragment recruitment analysis scripts to the manuscript "Single-cell-resolved genome atlas of prokaryoplankton inhabiting the ocean’s interior".

The repository contains bioinformatics workflows, visualization scripts, and statistical analysis scripts for recruiting metagenomic data against GORG-Dark Single Amplified Genomes (SAGs).

## Code Structure

The scripts are organized into numbered subdirectories indicating the running order:

### 01_fragment_recruitment
Core fragment recruitment workflows and analysis scripts.
- **Main Workflows**: `frag_recruit_local.smk`, `frag_recruit_sra.smk` for different data sources
- **Specialized Workflows**: Dark ocean, sunlit vs dark comparison, region-specific analyses
- **Utility Scripts**: Data selection and statistics running scripts

### 02_statistical_analysis
Statistical analysis scripts for interpreting fragment recruitment results.
- **Depth Analysis**: Assign depth niche preferences to individual SAGs
- **Comparative Analysis**: Cross-study and cross-environment comparisons
- **Ordination**: PCoA and clustering analyses
- **Abundance Analysis**: Normalization and statistical testing

### 03_visualization
Scripts for creating figures.
- **Global Maps**: Geographic visualizations of recruitment patterns
- **Rate Figures**: Recruitment rate visualizations across studies

## Dependencies

### Conda Environment

```yaml
name: gorg-dark
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  # Core bioinformatics tools
  - snakemake>=6.0           # Workflow management
  - trimmomatic>=0.39        # Read trimming and quality control
  - bwa                      # Read alignment with BWA-MEM algorithm
  - samtools                 # SAM/BAM file processing
  - bedtools                 # Genome arithmetic and interval manipulation
  
  # Python packages
  - pandas                   # Data manipulation and analysis
  - numpy                    # Numerical computing
  
  # R packages
  - r-base>=4.0              # R programming language
  - r-tidyverse              # Data manipulation and visualization (ggplot2, dplyr, etc.)
  - r-rstatix                # Statistical tests and analysis
  - r-furrr                  # Parallel processing with purrr syntax
  - r-janitor                # Data cleaning and exploration
  - r-rsvg                   # SVG rendering for graphics
  - r-ggimage                # Image plotting with ggplot2
  - r-maps                   # Geographic map data
  - r-scatterpie             # Pie charts on maps
  - r-rcolorbrewer           # Color palettes for data visualization
  - r-scales                 # Axis scaling and formatting
  - r-future                 # Parallel processing framework
  
  # Bioconductor packages
  - bioconductor-genomicalignments  # Working with aligned reads
  - bioconductor-genomicranges      # Working with genomic intervals
  - bioconductor-rsamtools          # Reading and writing BAM files
```

### Required Input Files From User

#### For `frag_recruit_local.smk` and related Snakemake workflows:
- `../../metadata/local_metag_list.txt`: List of metagenomic samples for recruiting public metagenomic reads
- `../../metag/from_collab/{metag}_1/2.fastq.gz`: Paired-end metagenomic reads in gzipped FASTQ format for recruiting local metagenomic reads
- `../../low_entropy/sags/bac/{bac}.fasta`: Bacterial reference SAGs in FASTA format
- `../../low_entropy/sags/arc/{arc}.fasta`: Archaeal reference SAGs in FASTA format

#### For statistical analysis scripts:
- `sag_abund_metag/norm_abund.csv`: Normalized abundance data in CSV format
- `metadata/metag_metat_sag_v*.csv`: Metadata for metagenomes and SAGs in CSV format
- `sag_depth_region_preference/`: Directory containing depth and region preference data
- `sag_PA_vs_FL/summary/statistics_w_pa_fl.csv`: Particle-associated vs free-living statistics

#### For visualization scripts:
- `gtdb-tk_v2_clean_genomes/`: Directory containing GTDB-Tk output tables
- `mapping/`: Directory containing mapping statistics and BAM files from the fragment recruitment analysis

## Workflow Usage

### Step 1: Fragment Recruitment
Run the fragment recruitment workflows from `scripts/01_fragment_recruitment/`. Choose the appropriate workflow based on your data source (local vs SRA, dark-only vs dark+sunlit, etc.).

### Step 2: Statistical Analysis
Once fragment recruitment is complete, run statistical analysis scripts from `scripts/02_statistical_analysis/`.

### Step 3: Visualization
Finally, generate figures and plots using scripts from `scripts/03_visualization/`.

Each subdirectory contains its own `README.md` with specific usage instructions and flowcharts.

## Citation
Chang, T., Pachiadaki, M.G., Gavelis, G.S., *et al*. Single-cell-resolved genome atlas of prokaryoplankton inhabiting the ocean’s interior.

## Data Availability
GORG-Dark SAGs are available at NCBI under bioproject [PRJNA1259050](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1259050).
