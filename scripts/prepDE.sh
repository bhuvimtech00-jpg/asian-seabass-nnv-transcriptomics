
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 08: Generate gene and transcript count matrices
# Tool: StringTie prepDE.py
# ============================================================

set -euo pipefail

# StringTie installation directory
STRINGTIE_DIR="/home/bhuvi/rnaseq/tools/stringtie-3.0.0.Linux_x86_64"

# StringTie output directory
STRINGTIE_OUT="/home/bhuvi/VNN_FINAL/StringTie_output2"

# Output directory for count matrices
COUNT_DIR="/home/bhuvi/VNN_FINAL/count_matrices"

# Create output directory
mkdir -p "$COUNT_DIR"

# Check prepDE.py availability
PREPDE="${STRINGTIE_DIR}/prepDE.py"

if [ ! -f "$PREPDE" ]; then
    echo "ERROR: prepDE.py not found."
    exit 1
fi

# Generate sample list
LIST_FILE="${COUNT_DIR}/list.txt"

> "$LIST_FILE"

for SAMPLE in C1 C2 C3 T1 T2 T3
do
    GTF_FILE="${STRINGTIE_OUT}/${SAMPLE}_transcript.gtf"

    if [ ! -f "$GTF_FILE" ]; then
        echo "ERROR: Missing StringTie output for $SAMPLE"
        exit 1
    fi

    echo -e "${SAMPLE}\t${GTF_FILE}" >> "$LIST_FILE"
done

# Generate gene and transcript count matrices
python3 "$PREPDE" \
    -i "$LIST_FILE" \
    -l 100 \
    -g "${COUNT_DIR}/gene_count_matrix.csv" \
    -t "${COUNT_DIR}/transcript_count_matrix.csv"

echo "=========================================="
echo "Count matrix generation completed."
echo "Output directory: $COUNT_DIR"
echo "=========================================="
