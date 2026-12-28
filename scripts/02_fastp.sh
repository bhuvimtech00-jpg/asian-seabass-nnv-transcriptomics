
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 02: Quality trimming and filtering using fastp
# ============================================================

set -euo pipefail

# Input directory containing raw paired-end FASTQ files
RAW_DIR="/home/bhuvi/DAA_RESTART/raw_reads"

# Output directory for filtered reads and fastp reports
OUT_DIR="/home/bhuvi/DAA_RESTART/fastp_filtered"

# Create output directory
mkdir -p "$OUT_DIR"

# Check fastp availability
if ! command -v fastp &> /dev/null; then
    echo "ERROR: fastp is not available in PATH."
    exit 1
fi

# Process paired-end reads for each sample
for R1 in "$RAW_DIR"/*_1.fastq; do

    # Check whether input files exist
    [ -e "$R1" ] || {
        echo "ERROR: No R1 FASTQ files found in $RAW_DIR"
        exit 1
    }

    SAMPLE=$(basename "$R1" _1.fastq)
    R2="${RAW_DIR}/${SAMPLE}_2.fastq"

    # Check matching R2 file
    if [ ! -f "$R2" ]; then
        echo "WARNING: Missing R2 file for $SAMPLE. Skipping."
        continue
    fi

    echo "Processing sample: $SAMPLE"

    fastp \
        -i "$R1" \
        -I "$R2" \
        -o "${OUT_DIR}/${SAMPLE}_1.clean.fastq.gz" \
        -O "${OUT_DIR}/${SAMPLE}_2.clean.fastq.gz" \
        --detect_adapter_for_pe \
        --correction \
        -w 16 \
        -q 30 \
        --length_required 70 \
        --html "${OUT_DIR}/${SAMPLE}_fastp.html" \
        --json "${OUT_DIR}/${SAMPLE}_fastp.json"

done

echo "=========================================="
echo "fastp processing completed successfully."
echo "Output directory: $OUT_DIR"
echo "=========================================="
