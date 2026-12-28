
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 04: Reference genome indexing using HISAT2
# Reference: GCF_001640805.2_TLL_Latcal_v3
# ============================================================

set -euo pipefail

# HISAT2 build executable
HISAT2_BUILD="/home/bhuvi/rnaseq/tools/hisat2/hisat2-build"

# Reference genome FASTA file
REFERENCE="/home/bhuvi/VNN_FINAL/GCF_001640805.2_TLL_Latcal_v3_genomic.fna"

# Directory to store HISAT2 index files
INDEX_DIR="/home/bhuvi/rnaseq/tools/hisat2/Lates_genome"

# Index prefix
INDEX_PREFIX="${INDEX_DIR}/genome_index"

# Check HISAT2 build executable
if [ ! -x "$HISAT2_BUILD" ]; then
    echo "ERROR: HISAT2-build executable not found."
    exit 1
fi

# Check reference genome file
if [ ! -f "$REFERENCE" ]; then
    echo "ERROR: Reference genome FASTA file not found."
    exit 1
fi

# Create index directory
mkdir -p "$INDEX_DIR"

echo "Building HISAT2 reference genome index..."

"$HISAT2_BUILD" \
    "$REFERENCE" \
    "$INDEX_PREFIX"

echo "=========================================="
echo "HISAT2 genome indexing completed."
echo "Reference: $REFERENCE"
echo "Index prefix: $INDEX_PREFIX"
echo "=========================================="
