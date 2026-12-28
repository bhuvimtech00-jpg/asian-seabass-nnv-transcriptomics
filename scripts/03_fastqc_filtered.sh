
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 03: Quality assessment of filtered reads using FastQC
# ============================================================

set -euo pipefail

# Input directory containing fastp-filtered reads
FILTERED_DIR="/home/bhuvi/DAA_RESTART/fastp_filtered"

# Output directory for FastQC reports
OUT_DIR="/home/bhuvi/DAA_RESTART/fastqc_filtered"

# Create output directory
mkdir -p "$OUT_DIR"

# Check FastQC availability
if ! command -v fastqc &> /dev/null; then
    echo "ERROR: FastQC is not available in PATH."
    exit 1
fi

# Run FastQC on filtered paired-end FASTQ files
fastqc \
    "$FILTERED_DIR"/*.fastq.gz \
    -o "$OUT_DIR" \
    -t 8

echo "=========================================="
echo "Post-filtering FastQC completed."
echo "Reports saved in: $OUT_DIR"
echo "=========================================="
