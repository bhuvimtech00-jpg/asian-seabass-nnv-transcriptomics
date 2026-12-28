
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 01: FastQC quality assessment of raw reads
# ============================================================

set -euo pipefail

# Input directory containing raw FASTQ files
RAW_DIR="/home/bhuvi/DAA_RESTART/raw_reads"

# Output directory for FastQC reports
OUT_DIR="/home/bhuvi/DAA_RESTART/fastqc_raw"

# Create output directory
mkdir -p "$OUT_DIR"

# Check FastQC availability
if ! command -v fastqc &> /dev/null; then
    echo "ERROR: FastQC is not available in PATH."
    exit 1
fi

# Run FastQC on all raw FASTQ files
fastqc \
    "$RAW_DIR"/*.fastq \
    -o "$OUT_DIR" \
    -t 8

echo "Raw read quality assessment completed."
echo "Reports saved in: $OUT_DIR"
