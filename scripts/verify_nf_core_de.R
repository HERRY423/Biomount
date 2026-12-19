# Offline reproduction of nf-core/differentialabundance test profile, commit
# 9a84f4bf1e581425c0fcb7edcec772998265eeb1. This fixture uses spoofed lengths.
# Run from the checkout with the DESeq2 1.34.0 BioContainer listed in docs/claim-packs.md.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1]))
suppressPackageStartupMessages(library(DESeq2))
source("biomount/deseq2_diagnostics.R")
stopifnot(as.character(packageVersion("DESeq2")) == "1.34.0",
          as.character(packageVersion("ashr")) == "2.2.54")
options(digits = 7, OutDec = ".")
dir.create(args[1], recursive = TRUE, mode = "0700")
file_out <- function(name) file.path(args[1], name)
pins <- read.delim("tests/upstream/sources.tsv", check.names = FALSE, row.names = 1)
checked <- function(name) {
    f <- file.path("tests/upstream", name)
    stopifnot(digest::digest(file = f, algo = "sha256", serialize = FALSE) == pins[name, "sha256"])
    f
}
samples <- read.delim(checked("SRP254919.samplesheet.sample_metadata.tsv"), row.names = 1)
input <- as.matrix(read.delim(checked("SRP254919.salmon.merged.gene_counts.top1000cov.assay.tsv"), row.names = 1))
lengths <- read.delim(checked("SRP254919.spoofed_lengths.tsv"), row.names = 1)
comparisons <- read.csv(checked("SRP254919.contrasts.csv"))
cmp <- comparisons[comparisons$id == "treatment_mCherry_hND6_", ]
contrast <- c(cmp$variable, cmp$target, cmp$reference)
stopifnot(identical(contrast, c("treatment", "hND6", "mCherry")), !nzchar(cmp$blocking),
          identical(colnames(input), rownames(samples)), !anyDuplicated(samples$sample_accession),
          identical(dim(input), c(1000L, 6L)), all(is.finite(input)), all(input >= 0),
          all(colSums(input) > 0), all(table(samples$treatment) == 3))
samples$treatment <- as.factor(samples$treatment)
keep <- rowSums(input >= 10) >= 1
mat <- round(input[keep, ])
stopifnot(nrow(mat) == 982L)
writeLines(rownames(mat), file_out("nf-core-family.txt"))
dds <- DESeqDataSetFromMatrix(mat, samples, ~ 0 + treatment)
len <- as.matrix(lengths[rownames(mat), colnames(mat)])
stopifnot(all(is.finite(len)), all(len > 0))
assays(dds)[["avgTxLength"]] <- len
dds <- DESeq(dds, test = "Wald", fitType = "parametric", minReplicatesForReplace = 7,
             useT = FALSE, sfType = "ratio", parallel = TRUE, BPPARAM = BiocParallel::MulticoreParam(1),
             quiet = TRUE)
# Match the module's printed precision for every column, including shrunken estimates.
shrunken <- lfcShrink(dds, type = "ashr", contrast = contrast)
original <- checked("treatment_mCherry_hND6_.deseq2.results.tsv")
expected <- read.delim(original, row.names = 1)
stopifnot(identical(rownames(shrunken), rownames(expected)))
printed <- format(as.data.frame(shrunken[, names(expected)]), nsmall = 8)
for (field in names(expected)) {
    raw <- trimws(printed[[field]])
    raw[raw == "NA"] <- NA_character_
    stopifnot(identical(as.numeric(raw), expected[[field]]))
}
diag <- biomount_deseq2_diagnostics(dds, contrast, original, file_out("nf-core-diagnostics.tsv"))
cook <- is.na(diag$pvalue) & !is.na(diag$pvalue_no_cook)
filter <- is.na(diag$padj) & !is.na(diag$padj_no_filter)
stopifnot(all(cook == is.na(expected$pvalue)), all(cook == is.na(expected$padj)),
          all(diag$max_cook[cook] > diag$cook_cutoff[cook]), sum(cook) == 22L, !any(filter))
writeLines(capture.output(sessionInfo()), file_out("environment.txt"))
cat("All 982 identifiers and five printed columns match. Disabling Cook filtering restores",
    sum(cook), "p-values. Disabling independent filtering restores", sum(filter), "adjusted p-values.\n")
