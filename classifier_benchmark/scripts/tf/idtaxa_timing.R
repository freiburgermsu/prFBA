# Time IdTaxa on a random subset of the distinct queries (one processor), to project the full run
suppressMessages(library(DECIPHER))
args <- commandArgs(TRUE); base <- args[1]; n <- as.integer(args[2])
t0 <- Sys.time(); ts <- readRDS(file.path(base, "tools/idtaxa/trainingSet.rds"))
cat("load minutes:", as.numeric(difftime(Sys.time(), t0, units = "mins")), "\n")
q <- readDNAStringSet(file.path(base, "tools/queries/unique.fasta"))
set.seed(1); s <- q[sample(length(q), n)]
t0 <- Sys.time()
ids <- IdTaxa(s, ts, type = "extended", strand = "top", threshold = 0, processors = 1, verbose = FALSE)
sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("n=%d secs=%.1f per_seq=%.3f s; full %d seqs at 1 proc = %.1f h\n", n, sec, sec / n, length(q), sec / n * length(q) / 3600))
