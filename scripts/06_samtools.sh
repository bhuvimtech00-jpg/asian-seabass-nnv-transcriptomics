
#!/bin/bash

# ============================================================
# Project: Asian seabass NNV transcriptome analysis
# Step 06: SAM to BAM conversion, sorting and indexing
# ============================================================

set -euo pipefail

# Directory containing HISAT2 SAM alignment files
ALIGN_DIR="/home/bhuvi/VNN_FINAL/Aligned_reads"

# Move to alignment directory
cd "$ALIGN_DIR"

echo "Starting SAM to BAM conversion..."

# Process all alignment SAM files
for SAM_FILE in *_alignment.sam
do
    # Check whether SAM files exist
    [ -e "$SAM_FILE" ] || {
        echo "ERROR: No SAM alignment files found."
        exit 1
    }

    SAMPLE="${SAM_FILE%_alignment.sam}"

    echo "Processing sample: $SAMPLE"

    # Convert SAM to sorted BAM
    samtools view -@ 20 -bS "$SAM_FILE" | \
        samtools sort -@ 20 \
        -o "${SAMPLE}.sorted.bam"

    # Index sorted BAM file
    samtools index "${SAMPLE}.sorted.bam"

    echo "Completed: ${SAMPLE}.sorted.bam"

done

echo "=========================================="
echo "SAM to BAM conversion completed."
echo "Sorted and indexed BAM files are available in:"
echo "$ALIGN_DIR"
echo "=========================================="
