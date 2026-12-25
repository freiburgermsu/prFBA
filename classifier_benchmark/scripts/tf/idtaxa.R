# IDTAXA (DECIPHER) on the shared reference: LearnTaxa once (cached), then IdTaxa on all distinct queries
# (include mode) in chunks of CHUNK sequences; each finished chunk is written to out/idtaxa_chunks/ and
# skipped on restart. The chunks are concatenated into out/idtaxa_official_unique.tsv at the end.
suppressMessages(library(DECIPHER))
args <- commandArgs(TRUE); base <- args[1]; procs <- as.integer(args[2])
chunk <- if (length(args) >= 3) as.integer(args[3]) else 5000L
model <- file.path(base, "tools/idtaxa/trainingSet.rds")
if (!file.exists(model)) {
  seqs <- readDNAStringSet(file.path(base, "tools/idtaxa/train.fasta"))
  tax <- names(seqs)
  t0 <- Sys.time()
  ts <- LearnTaxa(train = seqs, taxonomy = tax, verbose = TRUE)
  cat("LearnTaxa minutes:", as.numeric(difftime(Sys.time(), t0, units = "mins")), "\n")
  saveRDS(ts, model)
} else ts <- readRDS(model)
q <- readDNAStringSet(file.path(base, "tools/queries/unique.fasta"))
cdir <- file.path(base, "out/idtaxa_chunks"); dir.create(cdir, showWarnings = FALSE)
starts <- seq(1L, length(q), by = chunk)
for (k in seq_along(starts)) {
  f <- file.path(cdir, sprintf("chunk_%04d.tsv", k))
  if (file.exists(f)) next
  idx <- starts[k]:min(length(q), starts[k] + chunk - 1L)
  t0 <- Sys.time()
  ids <- IdTaxa(q[idx], ts, type = "extended", strand = "top", threshold = 0, processors = procs, verbose = FALSE)
  lines <- vapply(seq_along(ids), function(i) {
    x <- ids[[i]]
    paste(names(q)[idx[i]], paste(x$taxon, collapse = ";"), paste(round(x$confidence, 2), collapse = ";"),
          paste(x$rank, collapse = ";"), sep = "\t")
  }, "")
  writeLines(lines, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf("chunk %d/%d (%d seqs) %.1f min\n", k, length(starts),
      length(idx), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush(stdout())
}
fs <- file.path(cdir, sprintf("chunk_%04d.tsv", seq_along(starts)))
stopifnot(all(file.exists(fs)))
writeLines(unlist(lapply(fs, readLines)), file.path(base, "out/idtaxa_official_unique.tsv"))
cat("IdTaxa done\n")
