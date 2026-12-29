
###############################################################
## Differential Expression Analysis using DESeq2
## Organism: Lates calcarifer
## Analysis: lncRNA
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
setwd("C:/Users/Asus-2021/Downloads/mstn knockout/DAA/VNN_FINAL/DE")

############################
## Read lncRNA count matrix
############################

counts <- read.csv(
  "XR_counts.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

############################
## Remove genes with zero counts
############################

counts <- counts[rowSums(counts) > 0, ]

cat("lncRNAs after zero-count filtering:", nrow(counts), "\n")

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
  "Normalized_lncRNA_Counts.csv"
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

res$lncRNA_ID <- rownames(res)

write.csv(
  as.data.frame(res),
  "DESeq2_lncRNA_results.csv",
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
  "lncRNA_Dispersion_plot.png",
  width = 1000,
  height = 800
)

plotDispEsts(dds)

dev.off()

############################
## PCA plot
############################

png(
  "lncRNA_PCA_plot.png",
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
  "lncRNA_Sample_Distance_Heatmap.png",
  width = 1000,
  height = 1000
)

pheatmap(sampleDistMatrix)

dev.off()

############################
## MA plot
############################

png(
  "lncRNA_MA_plot.png",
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
  "lncRNA_Volcano_plot.png",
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
  ggtitle("lncRNA: Infected vs Control") +
  xlab("Log2 Fold Change") +
  ylab("-Log10 p-value")

dev.off()

############################
## Identify significant DE lncRNAs
############################

sig <- subset(
  res,
  !is.na(padj) &
    padj < 0.05 &
    abs(log2FoldChange) >= 1
)

cat(
  "Number of significant differentially expressed lncRNAs:",
  nrow(sig),
  "\n"
)

############################
## Save significant DE lncRNAs
############################

write.csv(
  as.data.frame(sig),
  "Significant_DE_lncRNAs.csv",
  row.names = TRUE
)

cat("lncRNA DESeq2 analysis completed successfully.\n")
