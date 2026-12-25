# Second IdTaxa worker: the same chunks as idtaxa.R (same model, chunk size and output files), taken from
# the last chunk downwards and skipping finished ones, so two processes share the run. At most the chunk
# where they meet is computed twice (identical output, written by atomic rename). idtaxa.R concatenates.
suppressMessages(library(DECIPHER))
args <- commandArgs(TRUE); base <- args[1]; procs <- as.integer(args[2]); chunk <- as.integer(args[3])
ts <- readRDS(file.path(base, "tools/idtaxa/trainingSet.rds"))
q <- readDNAStringSet(file.path(base, "tools/queries/unique.fasta"))
cdir <- file.path(base, "out/idtaxa_chunks")
starts <- seq(1L, length(q), by = chunk)
for (k in rev(seq_along(starts))) {
  f <- file.path(cdir, sprintf("chunk_%04d.tsv", k))
  if (file.exists(f)) next
  idx <- starts[k]:min(length(q), starts[k] + chunk - 1L)
  t0 <- Sys.time()
  ids <- IdTaxa(q[idx], ts, type = "extended", strand = "top", threshold = 0, processors = procs, verbose = FALSE)
  if (file.exists(f)) next
  lines <- vapply(seq_along(ids), function(i) {
    x <- ids[[i]]
    paste(names(q)[idx[i]], paste(x$taxon, collapse = ";"), paste(round(x$confidence, 2), collapse = ";"),
          paste(x$rank, collapse = ";"), sep = "\t")
  }, "")
  tmp <- paste0(f, ".rev.tmp"); writeLines(lines, tmp); file.rename(tmp, f)
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf("rev chunk %d/%d (%d seqs) %.1f min\n", k, length(starts),
      length(idx), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush(stdout())
}
cat("rev worker done\n")
