# iCAMP::bNTIn.p repeated several times (parallel workers are not seeded,
# so every run is an independent Monte Carlo estimate).
#   Rscript bnti_replicates.R <data_dir> <iterations> <n_runs> <nworker>
suppressPackageStartupMessages({library(ape); library(iCAMP)})
a <- commandArgs(trailingOnly = TRUE)
d <- a[1]; rand <- as.integer(a[2]); nr <- as.integer(a[3]); nw <- as.integer(a[4])
comm <- as.matrix(read.delim(file.path(d, "counts.tsv"), row.names = 1, check.names = FALSE))
dis <- cophenetic(read.tree(file.path(d, "tree.nwk")))[colnames(comm), colnames(comm)]
dir.create(file.path(d, "r", "bnti_reps"), showWarnings = FALSE)
for (k in seq_len(nr)) {
  b <- suppressMessages(bNTIn.p(comm, dis, nworker = nw, weighted = TRUE, rand = rand))$index
  write.table(b, file.path(d, "r", "bnti_reps", sprintf("run%02d.tsv", k)),
              sep = "\t", quote = FALSE, col.names = NA)
}
