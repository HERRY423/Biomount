stopifnot(mode == "seurat")
suppressPackageStartupMessages(library(SeuratObject))
obj <- readRDS(args[[2]])
if (!("Seurat" %in% attr(obj, "class", exact=TRUE))) stopifnot(inherits(obj, "Seurat"))
reject <- function(reason) {
  writeLines(reason, "seurat-error.txt")
  quit(status=2L)
}
# Some legacy visualization objects retain only normalized expression. Check the
# empty raw slot before dispatching methods that may require the original Seurat.
stored <- attr(obj, "assays", exact=TRUE)[[args[[3]]]]
if (is.null(stored)) reject("missing_assay")
slot <- attr(stored, "counts", exact=TRUE)
if (!is.null(slot) && !all(dim(slot) > 0)) reject("missing_counts")
assay <- obj[[args[[3]]]]
layers <- as.character(Layers(assay, search=NA))
raw <- grep("^counts($|[.])", layers, value=TRUE)
if (length(raw) == 0L) reject("missing_counts")
if (!identical(raw, "counts")) reject("split_counts")
mat <- LayerData(assay, layer="counts")
meta <- obj[[]]
if (!identical(colnames(mat), rownames(meta))) reject("cell_identity")
keys <- args[-(1:3)]
if (!all(keys %in% names(meta))) reject("missing_fields")
clean <- function(x) {
  x <- as.character(x)
  if (anyNA(x) || any(grepl("[\r\n\t]", x))) stop("missing or invalid labels")
  x
}
vals <- data.frame(barcode=clean(colnames(mat)), lapply(keys, function(k) clean(meta[[k]])),
                   check.names=FALSE, stringsAsFactors=FALSE)
names(vals) <- c("barcode","sample_id","donor_id","condition","cell_type","batch")[seq_along(vals)]
write.table(vals, "metadata.tsv", sep="\t", quote=FALSE, row.names=FALSE)
genes <- clean(rownames(mat))
writeLines(paste(genes, genes, sep="\t"), "features.tsv")
if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
validObject(mat)
if (!all(is.finite(mat@x)) || any(mat@x < 0) || any(mat@x != floor(mat@x)) || any(mat@x > 2^31 - 1))
  reject("invalid_counts")
out <- file("matrix.mtx", "wt")
writeLines(c("%%MatrixMarket matrix coordinate integer general",
            paste(nrow(mat), ncol(mat), length(mat@x))), out)
for (j in seq_len(ncol(mat))) {
  if (mat@p[j+1] == mat@p[j]) next
  z <- seq.int(mat@p[j]+1, mat@p[j+1])
  writeLines(paste(mat@i[z]+1, j, as.integer(mat@x[z])), out)
}
close(out)
versions("SeuratObject")
