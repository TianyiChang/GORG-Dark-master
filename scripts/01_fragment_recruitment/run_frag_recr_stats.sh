#!/bin/bash

# Title: Run Fragment Recruitment Statistics
# Purpose: Wrapper script to execute depth niche preference statistical analysis
#          on fragment recruitment results.
#
# Input:
#   - Fragment recruitment results (BAM files/counts) processed in previous steps.
#   - Metadata tables.
#
# Output:
#   - Statistical tables in 02_statistical_analysis/ (see the R script for details).
#
# Usage: 
#   bash run_frag_recr_stats.sh

# --- Settings ---
# Re-indexed paths to reflect new folder structure
SCRIPT_DIR="../02_statistical_analysis"
ANALYSIS_SCRIPT="sunlit_dark_stats_depth_layer_indiv_sags.r"

# --- Execution ---
if [ -f "$SCRIPT_DIR/$ANALYSIS_SCRIPT" ]; then
    echo "Running depth niche statistics..."
    Rscript "$SCRIPT_DIR/$ANALYSIS_SCRIPT" depth
else
    echo "Error: Statistical script not found at $SCRIPT_DIR/$ANALYSIS_SCRIPT"
    exit 1
fi
