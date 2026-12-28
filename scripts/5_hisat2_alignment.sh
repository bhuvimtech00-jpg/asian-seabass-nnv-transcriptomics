
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 05: Read alignment using HISAT2
# Reference: GCF_001640805.2_TLL_Latcal_v3
# ============================================================

set -euo pipefail

# HISAT2 executable
HISAT2_BIN="/home/bhuvi/rnaseq/tools/hisat2/hisat2"

# HISAT2 genome index prefix
GENOME_INDEX="/home/bhuvi/rnaseq/tools/hisat2/Lates_genome/genome_index"

# Known splice sites extracted from the reference annotation
SPLICE="/home/bhuvi/VNN_FINAL/Aligned_reads/splicesites.tsv"

# Input directory containing filtered paired-end reads
READS_DIR="/home/bhuvi/VNN_FINAL/fastp_filtered"

# Output directory
OUT_DIR="/home/bhuvi/VNN_FINAL/Aligned_reads"

# Create output directory
mkdir -p "$OUT_DIR"

# Check required files
if [ ! -x "$HISAT2_BIN" ]; then
    echo "ERROR: HISAT2 executable not found."
    exit 1
fi

if [ ! -f "$SPLICE" ]; then
    echo "ERROR: Splice-site file not found."
    exit 1
fi

# Process all six samples
for SAMPLE in C1 C2 C3 T1 T2 T3
do
    echo "=========================================="
    echo "Aligning sample: $SAMPLE"
    echo "=========================================="

    R1="${READS_DIR}/${SAMPLE}_1.clean.fastq.gz"
    R2="${READS_DIR}/${SAMPLE}_2.clean.fastq.gz"

    # Check paired-end input files
    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
        echo "ERROR: Paired-end reads missing for $SAMPLE."
        exit 1
    fi

    "$HISAT2_BIN" \
        -p 20 \
        -x "$GENOME_INDEX" \
        -1 "$R1" \
        -2 "$R2" \
        --dta \
        --known-splicesite-infile "$SPLICE" \
        --summary-file "${OUT_DIR}/${SAMPLE}_Summary.txt" \
        -S "${OUT_DIR}/${SAMPLE}_alignment.sam"

done

echo "=========================================="
echo "HISAT2 alignment completed for all samples."
echo "Output directory: $OUT_DIR"
echo "=========================================="
