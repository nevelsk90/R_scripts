# Read the output of mapping/star_bulk_rnaseq.sh into R: gene x sample counts, Ensembl IDs or symbols.
#   source("<R_scripts>/mapping/read_star_counts.R")
#   m <- read_star_counts("star_out")                       # Ensembl IDs, strand column as chosen by the run
#   m <- read_star_counts("star_out", symbols = TRUE)       # symbols from the index's geneInfo.tab, summed
#   m <- read_star_counts("star_out", samples = c("s1", "s2"))
# Older output (only *_ReadsPerGene.out.tab, no gene_counts.tsv) is read too; the strand column is then
# chosen with the rule of mapping.conf (STRAND_MIN). attr(m, "provenance") holds mapping_provenance.txt.

read_star_counts <- function(dir, samples = NULL, symbols = FALSE, strand_min = 0.8) {
  mat_file <- file.path(dir, "gene_counts.tsv")
  if (file.exists(mat_file)) {
    x <- utils::read.delim(mat_file, check.names = FALSE, stringsAsFactors = FALSE)
    m <- as.matrix(x[, -1, drop = FALSE]); rownames(m) <- x$gene_id
  } else {
    ff <- list.files(dir, pattern = "_ReadsPerGene\\.out\\.tab$", recursive = TRUE, full.names = TRUE)
    if (!length(ff)) stop("no gene_counts.tsv and no *_ReadsPerGene.out.tab in ", dir)
    names(ff) <- sub("_ReadsPerGene\\.out\\.tab$", "", basename(ff))
    tabs <- lapply(ff, function(f) { t <- utils::read.delim(f, header = FALSE); t[!startsWith(t$V1, "N_"), ] })
    ids <- tabs[[1]]$V1
    stopifnot(all(vapply(tabs, function(t) identical(t$V1, ids), TRUE)))
    f3 <- sum(vapply(tabs, function(t) sum(t$V3), 0)); f4 <- sum(vapply(tabs, function(t) sum(t$V4), 0))
    col <- if (f3 / (f3 + f4) > strand_min) "V3" else if (f4 / (f3 + f4) > strand_min) "V4" else "V2"
    message(sprintf("strand: forward %.0f, reverse %.0f -> %s", f3, f4,
                    c(V2 = "unstranded", V3 = "forward", V4 = "reverse")[col]))
    m <- sapply(tabs, `[[`, col); rownames(m) <- ids
  }
  if (!is.null(samples)) {
    miss <- setdiff(samples, colnames(m))
    if (length(miss)) stop("samples not found: ", paste(miss, collapse = ", "))
    m <- m[, samples, drop = FALSE]
  }
  prov_file <- file.path(dir, "mapping_provenance.txt")
  prov <- if (file.exists(prov_file)) readLines(prov_file) else NULL
  if (symbols) {
    idx <- sub("^index\t", "", grep("^index\t", prov, value = TRUE))
    if (!length(idx)) stop("symbols = TRUE needs the index path in mapping_provenance.txt")
    gi <- utils::read.delim(file.path(idx, "geneInfo.tab"), header = FALSE, skip = 1,
                            col.names = c("gene_id", "symbol", "biotype"), stringsAsFactors = FALSE)
    sym <- gi$symbol[match(rownames(m), gi$gene_id)]
    keep <- !is.na(sym) & nzchar(sym)
    message(sprintf("symbols: %d of %d genes named", sum(keep), nrow(m)))
    m <- rowsum(m[keep, , drop = FALSE], sym[keep], reorder = TRUE)
  }
  attr(m, "provenance") <- prov
  m
}
