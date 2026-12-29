
###############################################################
## Differential Expression Analysis using DESeq2
## Organism: Lates calcarifer
## Analysis: mRNA
## Comparison: Infected vs Control
###############################################################

############################
## Load libraries
############################

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

############################
## Set working directory
############################

# Update this path to your analysis directory
setwd("C:/Users/Asus-2021/Documents/RCB UCSD training/Bulk_Transcriptomics")

############################
## Read count matrix
############################

counts <- read.delim(
  "mRNA_counts.txt",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

############################
## Remove genes with zero counts
############################

counts <- counts[rowSums(counts) > 0, ]

cat("Genes after filtering:", nrow(counts), "\n")

############################
## Read metadata
############################

metadata <- read.csv(
  "metadata.csv",
  row.names = 1,
  check.names = FALSE
)

############################
## Check sample order
############################

if (!all(colnames(counts) %in% rownames(metadata))) {
  stop("Sample names in count matrix and metadata do not match.")
}

metadata <- metadata[colnames(counts), , drop = FALSE]

if (!all(colnames(counts) == rownames(metadata))) {
  stop("Sample order does not match.")
}

cat("Sample order verified.\n")

############################
## Define experimental groups
############################

metadata$condition <- factor(
  metadata$condition,
  levels = c("Control", "Infected")
)

if (any(is.na(metadata$condition))) {
  stop("Unexpected or missing condition labels in metadata.")
}

############################
## Create DESeq2 object
############################

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ condition
)

############################
## Run DESeq2
############################

dds <- DESeq(dds)

############################
## Normalized counts
############################

normalized_counts <- counts(dds, normalized = TRUE)

write.csv(
  normalized_counts,
  "Normalized_Counts.csv"
)

############################
## Differential expression
############################

# Infected vs Control
res <- results(
  dds,
  contrast = c("condition", "Infected", "Control")
)

res <- res[order(res$padj), ]

res$GeneID <- rownames(res)

write.csv(
  as.data.frame(res),
  "DESeq2_results.csv",
  row.names = FALSE
)

############################
## VST transformation
############################

vsd <- vst(dds)

############################
## Dispersion plot
############################

png(
  "Dispersion_plot.png",
  width = 1000,
  height = 800
)

plotDispEsts(dds)

dev.off()

############################
## PCA plot
############################

png(
  "PCA_plot.png",
  width = 1000,
  height = 800
)

plotPCA(
  vsd,
  intgroup = "condition"
)

dev.off()

############################
## Sample distance heatmap
############################

sampleDists <- dist(t(assay(vsd)))

sampleDistMatrix <- as.matrix(sampleDists)

rownames(sampleDistMatrix) <- colnames(vsd)
colnames(sampleDistMatrix) <- colnames(vsd)

png(
  "Sample_Distance_Heatmap.png",
  width = 1000,
  height = 1000
)

pheatmap(sampleDistMatrix)

dev.off()

############################
## MA plot
############################

png(
  "MA_plot.png",
  width = 1000,
  height = 800
)

plotMA(
  res,
  ylim = c(-5, 5)
)

dev.off()

############################
## Volcano plot
############################

volcano <- as.data.frame(res)

volcano$Significant <- ifelse(
  !is.na(volcano$padj) &
    volcano$padj < 0.05 &
    abs(volcano$log2FoldChange) >= 1,
  "Significant",
  "Not Significant"
)

volcano$negLog10P <- -log10(
  pmax(volcano$pvalue, .Machine$double.xmin)
)

png(
  "Volcano_plot.png",
  width = 1000,
  height = 800
)

ggplot(
  volcano,
  aes(
    x = log2FoldChange,
    y = negLog10P,
    color = Significant
  )
) +
  geom_point(size = 2, na.rm = TRUE) +
  theme_classic() +
  ggtitle("Infected vs Control") +
  xlab("Log2 Fold Change") +
  ylab("-Log10 p-value")

dev.off()

############################
## Identify significant DEGs
############################

sig <- subset(
  res,
  !is.na(padj) &
    padj < 0.05 &
    abs(log2FoldChange) >= 1
)

cat(
  "Number of significant genes:",
  nrow(sig),
  "\n"
)

############################
## Save significant DEGs
############################

write.csv(
  as.data.frame(sig),
  "Significant_DEGs.csv",
  row.names = TRUE
)

cat("DESeq2 mRNA analysis completed successfully.\n")
