# Fragment Recruitment Scripts

This directory contains the core fragment recruitment workflows and analysis scripts. These are the main computational pipelines that map metagenomic reads against GORG-Dark Single Amplified Genomes (SAGs).

## Main Scripts

### Core Fragment Recruitment Workflows
- [`frag_recruit_local.smk`](frag_recruit_local.smk) - Snakemake workflow for local metagenomic data processing
- [`frag_recruit_sra.smk`](frag_recruit_sra.smk) - Snakemake workflow for SRA (Sequence Read Archive) data processing

### Specialized Workflows
- [`frag_recruit_local_dark.smk`](frag_recruit_local_dark.smk) - Specialized workflow for dark ocean samples
- [`frag_recruit_local_dark_sunlit.smk`](frag_recruit_local_dark_sunlit.smk) - Workflow comparing dark and sunlit ocean samples
- [`frag_recruit_sra_dark.smk`](frag_recruit_sra_dark.smk) - SRA workflow specialized for dark ocean data
- [`frag_recruit_sra_dark_sunlit.smk`](frag_recruit_sra_dark_sunlit.smk) - SRA workflow for dark vs sunlit comparison

### Utility / Helper Scripts
- [`frag_recruit_select_epi_metag.r`](frag_recruit_select_epi_metag.r) - Selects epipelagic metagenomes for analysis
- [`run_frag_recr_stats.sh`](run_frag_recr_stats.sh) - Shell script to run fragment recruitment statistics
- [`main.sh`](main.sh) - Original orchestration script used on the SCGC cluster (creates folders, exports conda envs, and launches Snakemake runs)

## Flowchart: Fragment Recruitment Workflow

```text
                [Metadata + FASTQ reads + SAG references]
                                   |
                                   v
                    +-------------------------------+
                    |   Choose data source type     |
                    +-------------------------------+
                      |                         |
                      v                         v
          [Local metagenomes]          [SRA / public metagenomes]
                      |                         |
                      v                         v
          frag_recruit_local.smk        frag_recruit_sra.smk
                      |                         |
                      v                         v
        mapping/ BAMs, coverage        mapping/ BAMs, coverage
                      |                         |
                      +-----------+-------------+
                                  |
                                  v
           (Downstream: 02_statistical_analysis and 03_visualization)


Optional specialized branches
-----------------------------

  frag_recruit_local_dark.smk
              |
              v
    Dark-only local metagenomes


  frag_recruit_local_dark_sunlit.smk
              |
              v
    Joint dark + sunlit local metagenomes


  frag_recruit_sra_dark.smk
              |
              v
    Dark-only SRA metagenomes


  frag_recruit_sra_dark_sunlit.smk
              |
              v
    Joint dark + sunlit SRA metagenomes


Helper scripts
--------------

  frag_recruit_select_epi_metag.r
              |
              v
    Selects subset of epipelagic runs used by the
    Snakemake workflows above

  run_frag_recr_stats.sh
              |
              v
    Convenience wrapper to run recruitment-related statistics
```

## Usage

### Basic Workflow
1. Prepare your input data (metagenomic reads and SAG references)
2. Choose the appropriate workflow based on your data source:
   - Use `frag_recruit_local.smk` for local metagenomic data
   - Use `frag_recruit_sra.smk` for SRA data
3. Run specialized workflows if focusing on specific ocean regions or depth zones

### Input Requirements
- Metagenomic reads in FASTQ format (paired-end)
- GORG-Dark SAG reference sequences in FASTA format
- Appropriate metadata files for sample information

### Output
- BAM files with read alignments
- Mapping statistics and coverage data
- Normalized abundance matrices
- Summary reports

## Dependencies

- BWA for read alignment
- Samtools for BAM file processing
- Bedtools for genomic interval operations
- Snakemake for workflow management
- R for data processing and selection scripts
