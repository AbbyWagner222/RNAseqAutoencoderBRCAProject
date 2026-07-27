library(TCGAbiolinks)

library(SummarizedExperiment)

setwd("/Users/abby/rbif125/rnaseq-autoencoder-brca")
query <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query)
data <- GDCprepare(query)

counts <- assay(data, "unstranded")  #raw counts matrix, genes x samples
write.csv(counts, "data/raw_counts.csv")

#PAM50 subtype labels, from the PanCancer Atlas subtype table
subtypes <- TCGAquery_subtype(tumor = "brca")
labels <- subtypes[, c("patient", "BRCA_Subtype_PAM50")]
write.csv(labels, "data/pam50_labels.csv", row.names = FALSE)

library(DESeq2)

counts_int <- round(as.matrix(counts))  # DESeq2 requires integer counts

col_data <- data.frame(
  row.names = colnames(counts_int),
  condition = rep("tumor", ncol(counts_int))
)

dds <- DESeqDataSetFromMatrix(
  countData = counts_int,
  colData = col_data,
  design = ~1
)

dds <- dds[rowSums(counts(dds)) > 10, ]

vsd <- vst(dds, blind = TRUE)
vst_matrix <- assay(vsd)

write.csv(vst_matrix, "data/vst_normalized.csv")

cat("Wrote", nrow(vst_matrix), "genes x", ncol(vst_matrix), "samples to data/vst_normalized.csv\n")