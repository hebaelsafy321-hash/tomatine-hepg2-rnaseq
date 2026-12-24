# Differential expression: alpha-tomatine (6h, 24h) vs PBS
# Run from the repository root: Rscript scripts/05_deseq2_analysis.R
library(biomaRt)
library(DESeq2)
library(pheatmap)

dir.create("results", showWarnings = FALSE)

# 1. Load counts
counts <- as.matrix(read.delim("results/transcript_counts_matrix.tsv",
                               row.names = 1, check.names = FALSE))
rownames(counts) <- gsub("\\..*", "", rownames(counts))   # drop ENST version

# 2. Annotate transcripts and sum to gene level
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
annot <- getBM(attributes = c("ensembl_transcript_id", "hgnc_symbol"),
               filters = "ensembl_transcript_id",
               values = rownames(counts), mart = mart)
annot <- annot[annot$hgnc_symbol != "" & !duplicated(annot$ensembl_transcript_id), ]
counts <- counts[rownames(counts) %in% annot$ensembl_transcript_id, ]
genes <- annot$hgnc_symbol[match(rownames(counts), annot$ensembl_transcript_id)]
counts <- round(rowsum(counts, group = genes))

# 3. Sample metadata
meta <- read.csv("metadata/SraRunTable.csv")
rownames(meta) <- meta$Run
meta <- meta[colnames(counts), ]
levs <- c("PBS", "a-tomatine treatment 6h", "a-tomatine treatment 24h")
meta$treatment <- factor(meta$treatment, levels = levs)
stopifnot(!anyNA(meta$treatment))

# 4. DESeq2
dds <- DESeq(DESeqDataSetFromMatrix(counts, meta, ~ treatment))
contrasts <- list("6h_vs_control"  = levs[c(2, 1)],
                  "24h_vs_control" = levs[c(3, 1)],
                  "24h_vs_6h"      = levs[c(3, 2)])
res <- lapply(contrasts, function(x) {
  r <- as.data.frame(results(dds, contrast = c("treatment", x)))
  r <- r[complete.cases(r), ]
  r[order(r$padj), ]
})

# 5. Save results (padj < 0.05 and |log2FC| > 2)
is_sig <- function(r) r$padj < 0.05 & abs(r$log2FoldChange) > 2
for (n in names(res)) {
  sig <- res[[n]][is_sig(res[[n]]), ]
  write.csv(res[[n]], file.path("results", paste0("DEG_results_", n, ".csv")))
  write.csv(sig, file.path("results", paste0("Significant_DEGs_", n, ".csv")))
  cat(n, ": up =", sum(sig$log2FoldChange > 0),
      " down =", sum(sig$log2FoldChange < 0), "\n")
}

# 6. Plots
ntd <- normTransform(dds)

png("results/pca.png", 1600, 1200, res = 200)
print(plotPCA(ntd, intgroup = "treatment"))
dev.off()

r24 <- res[["24h_vs_control"]]
top <- head(rownames(r24)[is_sig(r24)], 25)   # 25 lowest padj
pheatmap(assay(ntd)[top, ], annotation_col = meta["treatment"],
         filename = "results/heatmap_top25.png", width = 8, height = 7)

png("results/volcano_24h_vs_control.png", 1600, 1200, res = 200)
plot(r24$log2FoldChange, -log10(r24$pvalue), pch = 20,
     main = "Volcano: 24h vs Control",
     xlab = "log2 fold change", ylab = "-log10(p-value)")
points(r24$log2FoldChange[is_sig(r24)], -log10(r24$pvalue[is_sig(r24)]),
       pch = 20, col = "red")
dev.off()

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
