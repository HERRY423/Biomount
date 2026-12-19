# An independent check on the four paired airway cell lines. Preserve all rows.
suppressPackageStartupMessages(library(DESeq2))
source("biomount/deseq2_diagnostics.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]),
          digest::digest(file = args[1], algo = "sha256", serialize = FALSE) ==
              "98d05e82867ae4bed92295eb8863ab6c1aa694876f2b29b455c30a559f801cd0")
load(args[1])
m <- assay(airway)
samples <- data.frame(colData(airway)[, c("cell", "dex")])
samples$dex <- factor(samples$dex, levels = c("untrt", "trt"))
stopifnot(identical(dim(m), c(63677L, 8L)), identical(colnames(m), rownames(samples)),
          all(is.finite(m)), all(m >= 0), all(m == round(m)), all(table(samples$cell, samples$dex) == 1),
          qr(model.matrix(~ cell + dex, data = samples))$rank == 5L)
dir.create(args[2], mode = "0700")
out <- function(name) file.path(args[2], name)
writeLines(rownames(m), out("family.txt"))
write.table(data.frame(sample_id = rownames(samples), samples), out("design.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
dds <- DESeq(DESeqDataSetFromMatrix(m, samples, ~ cell + dex), quiet = TRUE, parallel = FALSE)
contrast <- c("dex", "trt", "untrt")
full <- results(dds, contrast = contrast, alpha = 0.1)
options(digits = 17, OutDec = ".")
write.table(data.frame(gene_id = rownames(full), as.data.frame(full)),
            out("results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
biomount_deseq2_diagnostics(dds, contrast, out("results.tsv"), out("diagnostics.tsv"))
# Derive expected categories directly from each fit, independently of the exporter.
expected <- function(model, observed, filename) {
    unfiltered <- results(model, contrast = contrast, alpha = 0.1, independentFiltering = FALSE)
    uncensored <- results(model, contrast = contrast, alpha = 0.1, cooksCutoff = FALSE)
    independent <- is.na(observed$padj) & !is.na(unfiltered$padj)
    cook <- is.na(observed$pvalue) & !is.na(uncensored$pvalue)
    reason <- rep("tested", nrow(observed))
    reason[observed$baseMean == 0] <- "zero_mean"
    reason[independent] <- "independent_filter_replayed"
    reason[cook] <- "cook_outlier_replayed"
    stopifnot(identical(rownames(unfiltered), rownames(observed)),
              identical(rownames(uncensored), rownames(observed)),
              any(independent), any(reason == "zero_mean"), !any(independent & cook),
              all((reason == "tested") == !is.na(observed$padj)))
    write.table(data.frame(id = rownames(observed), reason = reason), out(filename),
                sep = "\t", row.names = FALSE, quote = FALSE)
    sum(cook)
}
stopifnot(expected(dds, full, "expected.tsv") == 0)
# Deliberately omit blocking while keeping all counts, sample IDs and the
# contrast fixed. Both tables have valid BH arithmetic. Only one design
# accounts for observing the same cell lines in both conditions.
unblocked <- DESeq(DESeqDataSetFromMatrix(m, samples, ~ dex), quiet = TRUE, parallel = FALSE)
other <- results(unblocked, contrast = contrast, alpha = 0.1)
stopifnot(identical(rownames(full), rownames(other)), identical(colnames(dds), colnames(unblocked)))
write.table(data.frame(gene_id = rownames(other), as.data.frame(other)),
            out("unblocked.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
biomount_deseq2_diagnostics(unblocked, contrast, out("unblocked.tsv"), out("unblocked-diagnostics.tsv"))
stopifnot(expected(unblocked, other, "unblocked-expected.tsv") > 0)
selected <- function(p) !is.na(p) & p < 0.1
both <- !is.na(full$padj) & !is.na(other$padj)
left <- selected(full$padj)
right <- selected(other$padj)
write.table(data.frame(tested_in_both = sum(both), selected_in_both = sum(left & right),
                       paired_only = sum(left & !right), unblocked_only = sum(right & !left),
                       discordant_among_tested_in_both = sum(both & (left != right))),
            out("selection.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
