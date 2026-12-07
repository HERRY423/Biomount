# Using the mount from R (Rscript / RStudio on the Linux host or VM).
library(jsonlite)

bio_dir <- Sys.getenv("BIO", file.path(Sys.getenv("HOME"), "bio"))

bio <- function(tool, ..., retries = 20) {
  args <- toJSON(list(...), auto_unbox = TRUE)
  for (i in seq_len(retries)) {
    out <- suppressWarnings(system2(file.path(bio_dir, "tools", tool), shQuote(args),
                                    stdout = TRUE, stderr = TRUE))
    status <- attr(out, "status")
    txt <- paste(out, collapse = "\n")
    if (is.null(status) || status == 0) {
      if (identical(list(...)$format, "tsv")) return(read.delim(text = txt, check.names = FALSE))
      if (startsWith(trimws(txt), "{")) return(fromJSON(txt))
      return(txt)
    }
    if (grepl("BIOMOUNT_PENDING", txt)) { Sys.sleep(3); next }
    stop(txt)
  }
  stop("still pending: ", tool)
}

# Gene-level constraint for a DE gene list
genes <- c("TP53", "PTEN", "BRCA2")
constraint <- do.call(rbind, lapply(genes, function(g) {
  r <- bio("gnomad_constraint", gene = g)
  data.frame(gene = r$gene, pLI = r$pLI, LOEUF = r$LOEUF)
}))
print(constraint)

# Reactome pathways for a protein as a data.frame
head(bio("pathways", protein = "EGFR", format = "tsv"))

# Gene dossier is a plain markdown file
cat(head(readLines(file.path(bio_dir, "resources/bio/gene/TP53/summary.md")), 12), sep = "\n")
