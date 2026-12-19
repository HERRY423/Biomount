# Run in the same trusted R session and on the same fitted model as the export.
# No counts, sample identities or expression matrix are written to the diagnostics.
biomount_deseq2_diagnostics <- function(dds, contrast, results_file, out, alpha = 0.1) {
    stopifnot(inherits(dds, "DESeqDataSet"), !file.exists(out),
              is.character(contrast), length(contrast) == 3L, all(nzchar(contrast)),
              length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1,
              !grepl("[.]gz$", results_file, ignore.case = TRUE))
    hash <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
    pin <- hash(results_file)
    res <- function(...) DESeq2::results(dds, contrast = contrast, alpha = alpha,
                                          pAdjustMethod = "BH", parallel = FALSE, ...)
    full <- res()
    no_cook <- res(cooksCutoff = FALSE)
    no_filter <- res(independentFiltering = FALSE)
    model <- attr(dds, "modelMatrix")
    cooks <- S4Vectors::mcols(dds)$maxCooks
    threshold <- unname(S4Vectors::metadata(full)$filterThreshold)
    ids <- rownames(full)
    stopifnot(is.matrix(model), nrow(model) > ncol(model), qr(model)$rank == ncol(model),
              length(cooks) == length(ids), length(threshold) == 1L,
              identical(rownames(no_cook), ids), identical(rownames(no_filter), ids),
              identical(as.numeric(full$pvalue), as.numeric(no_filter$pvalue)),
              !anyDuplicated(ids), !any(grepl("[[:cntrl:]]", ids)), all(nzchar(ids)),
              identical(pin, hash(results_file)))
    df <- data.frame(gene_id = ids, table_sha256 = pin,
                     deseq2_version = as.character(utils::packageVersion("DESeq2")),
                     baseMean = full$baseMean, pvalue = full$pvalue, padj = full$padj,
                     pvalue_no_cook = no_cook$pvalue, padj_no_filter = no_filter$padj,
                     max_cook = cooks, cook_cutoff = stats::qf(.99, ncol(model), nrow(model) - ncol(model)),
                     filter_threshold = threshold)
    old <- options(digits = 17, scipen = 0, OutDec = ".")
    on.exit(options(old), add = TRUE)
    utils::write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(df)
}
