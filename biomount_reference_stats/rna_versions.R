# Fixed, non-interactive backends. The model only sees numeric indices and raw counts.
args <- commandArgs(trailingOnly=TRUE)
options(digits=17, scipen=0, warn=1)
mode <- args[[1]]
versions <- function(packages) {
  deps <- unique(c(packages, intersect(loadedNamespaces(), c("Matrix", "limma", "S4Vectors",
                    "SummarizedExperiment", "BiocGenerics", "locfit", "BiocParallel", "matrixStats", "MASS"))))
  v <- c(R=as.character(getRversion()), platform=R.version$platform, setNames(vapply(deps, function(k)
    as.character(packageVersion(k)), character(1)), deps))
  writeLines(paste(names(v), v, sep="\t"), "versions.tsv")
}
