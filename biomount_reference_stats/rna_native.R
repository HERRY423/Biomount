stopifnot(mode %in% c("DESeq2", "edgeR"))
if (!requireNamespace(mode, quietly=TRUE)) stop("requested Bioconductor package unavailable")
versions(mode)
if (args[[2]] == "version") quit(status=0)
meta <- read.delim("design.tsv", colClasses="integer")
m <- as.matrix(read.table("counts.tsv", sep="\t", colClasses="integer"))
stopifnot(!anyNA(m), ncol(m) == nrow(meta), all(m >= 0))
colnames(m) <- rownames(meta) <- paste0("l", seq_len(ncol(m)))
rownames(m) <- paste0("g", seq_len(nrow(m)))
meta$arm <- factor(meta$arm, levels=c(0, 1), labels=c("reference", "target"))
meta$batch <- factor(meta$batch)
meta$donor <- factor(meta$donor)
terms <- c(if (args[[3]] == "paired") "donor", if (nlevels(meta$batch)>1) "batch", "arm")
formula <- reformulate(terms)
design <- model.matrix(formula, data=meta)
blocked <- function(reason) {
  writeLines(reason, "blocked")
  quit(status=0)
}
if (qr(design)$rank < ncol(design)) blocked("confounded_design")
if (nrow(design) <= ncol(design)) blocked("no_residual_df")
if (any(colSums(m) == 0)) blocked("zero_filtered_library")
if (mode == "DESeq2") {
  d <- DESeq2::DESeqDataSetFromMatrix(m, meta, formula)
  d <- DESeq2::DESeq(d, sfType="poscounts", quiet=TRUE, parallel=FALSE)
  res <- DESeq2::results(d, contrast=c("arm", "target", "reference"), independentFiltering=FALSE,
                         pAdjustMethod="BH", parallel=FALSE)
  result <- data.frame(log2_fold_change=res$log2FoldChange, se=res$lfcSE, statistic=res$stat,
                       p_value=res$pvalue, q_value=res$padj)
  norm <- DESeq2::sizeFactors(d)
  fit <- attr(DESeq2::dispersionFunction(d), "fitType")
} else {
  y <- edgeR::calcNormFactors(edgeR::DGEList(counts=m), method="TMM")
  y <- edgeR::estimateDisp(y, design)
  fitobj <- edgeR::glmQLFit(y, design)
  res <- edgeR::glmQLFTest(fitobj, coef="armtarget")$table
  result <- data.frame(log2_fold_change=res$logFC, se=NA_real_, statistic=res$F,
                       p_value=res$PValue, q_value=p.adjust(res$PValue, method="BH"))
  norm <- y$samples$norm.factors
  fit <- "quasi-likelihood"
}
stopifnot(identical(rownames(res), rownames(m)), length(norm) == ncol(m))
write.table(result, "results.tsv", sep="\t", quote=FALSE, row.names=FALSE, na="")
writeLines(c(paste("~", paste(terms, collapse=" + ")), fit, as.character(norm)), "fit.txt")
