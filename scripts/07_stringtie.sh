
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 07: Transcript quantification using StringTie
# ============================================================

set -euo pipefail

# StringTie executable
STRINGTIE="/home/bhuvi/rnaseq/tools/stringtie-3.0.0.Linux_x86_64/stringtie"

# Directory containing sorted BAM files
BAM_DIR="/home/bhuvi/VNN_FINAL/Aligned_reads"

# Output directory
OUT_DIR="/home/bhuvi/VNN_FINAL/StringTie_output2"

# Reference annotation in GTF format
GTF="/home/bhuvi/VNN_FINAL/Lates_annotation.gtf"

# Create output directory
mkdir -p "$OUT_DIR"

# Check required files
if [ ! -x "$STRINGTIE" ]; then
    echo "ERROR: StringTie executable not found."
    exit 1
fi

if [ ! -f "$GTF" ]; then
    echo "ERROR: Reference GTF annotation not found."
    exit 1
fi

# Process all six samples
for SAMPLE in C1 C2 C3 T1 T2 T3
do
    echo "=========================================="
    echo "Running StringTie for: $SAMPLE"
    echo "=========================================="

    BAM="${BAM_DIR}/${SAMPLE}.sorted.bam"

    if [ ! -f "$BAM" ]; then
        echo "ERROR: BAM file not found: $BAM"
        exit 1
    fi

    "$STRINGTIE" \
        "$BAM" \
        -G "$GTF" \
        -e \
        -p 50 \
        -A "${OUT_DIR}/${SAMPLE}_gene_abundance.tsv" \
        -o "${OUT_DIR}/${SAMPLE}_transcript.gtf"

done

echo "=========================================="
echo "StringTie quantification completed."
echo "Output directory: $OUT_DIR"
echo "=========================================="
