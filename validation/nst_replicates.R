# NST::tNST repeated with several seeds, to measure Monte Carlo spread.
#   Rscript nst_replicates.R <data_dir> <iterations> <n_seeds> <nworker>
suppressPackageStartupMessages(library(NST))
a <- commandArgs(trailingOnly = TRUE)
d <- a[1]; rand <- as.integer(a[2]); ns <- as.integer(a[3]); nw <- as.integer(a[4])
comm <- as.matrix(read.delim(file.path(d, "counts.tsv"), row.names = 1, check.names = FALSE))
grp <- read.delim(file.path(d, "groups.tsv"), row.names = 1, check.names = FALSE)
res <- do.call(rbind, lapply(seq_len(ns), function(s) {
  set.seed(1000 + s)
  r <- suppressMessages(tNST(comm, grp, dist.method = "jaccard", rand = rand,
                             nworker = nw, null.model = "PF"))$index.grp
  data.frame(seed = s, group = r$group, ST = r[, 3], NST = r[, 4], MST = r[, 5])
}))
write.table(res, file.path(d, "r", "nst_replicates.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
