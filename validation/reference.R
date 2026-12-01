# Reference values from the R packages used in the literature.
#
#   Rscript reference.R <data_dir> <iterations> <seed> <nworker>
#
# Writes, in <data_dir>/r/:
#   bmntd_obs.tsv  picante::comdistnt (abundance-weighted) -- deterministic
#   bray_obs.tsv   vegan::vegdist(method = "bray")          -- deterministic
#   bnti.tsv       iCAMP::bNTIn.p  (taxa shuffle, Stegen et al. 2012/2013)
#   rc_bray.tsv    iCAMP::RC.pc    (Raup-Crick, Stegen et al. 2013)
#   nst_group.tsv / nst_pair.tsv  NST::tNST (Ning et al. 2019), Ruzicka, PF
#   nst_group_bray.tsv            NST::tNST with Bray-Curtis
suppressPackageStartupMessages({
  library(ape); library(picante); library(vegan); library(iCAMP); library(NST)
})
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; rand <- as.integer(args[2]); seed <- as.integer(args[3])
nw <- as.integer(args[4])
out <- file.path(d, "r"); dir.create(out, showWarnings = FALSE)

comm <- as.matrix(read.delim(file.path(d, "counts.tsv"), row.names = 1,
                             check.names = FALSE))
tree <- read.tree(file.path(d, "tree.nwk"))
grp <- read.delim(file.path(d, "groups.tsv"), row.names = 1,
                  check.names = FALSE)
dis <- cophenetic(tree)[colnames(comm), colnames(comm)]
timing <- data.frame(analysis = character(), seconds = numeric())
tick <- function(label, t0) {
  timing[nrow(timing) + 1, ] <<- list(label, as.numeric(Sys.time() - t0, units = "secs"))
}
wr <- function(m, f) write.table(m, file.path(out, f), sep = "\t",
                                 quote = FALSE, col.names = NA)

wr(as.matrix(comdistnt(comm, dis, abundance.weighted = TRUE)), "bmntd_obs.tsv")
wr(as.matrix(vegdist(comm, method = "bray")), "bray_obs.tsv")

set.seed(seed)
t0 <- Sys.time()
bn <- bNTIn.p(comm, dis, nworker = nw, weighted = TRUE, rand = rand)
tick("betaNTI (iCAMP::bNTIn.p)", t0)
wr(bn$index, "bnti.tsv")

set.seed(seed)
t0 <- Sys.time()
rc <- RC.pc(comm, rand = rand, nworker = nw, weighted = TRUE, sig.index = "RC")
tick("RCbray (iCAMP::RC.pc)", t0)
wr(rc$index, "rc_bray.tsv")

for (m in c("jaccard", "bray")) {
  set.seed(seed)
  t0 <- Sys.time()
  ns <- suppressMessages(tNST(comm, grp, dist.method = m,
                              abundance.weighted = TRUE, rand = rand,
                              nworker = nw, null.model = "PF"))
  tick(paste0("NST, ", m, " (NST::tNST)"), t0)
  sfx <- if (m == "jaccard") "" else "_bray"
  write.table(ns$index.grp, file.path(out, paste0("nst_group", sfx, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(ns$index.pair, file.path(out, paste0("nst_pair", sfx, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(timing, file.path(out, "timing.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
writeLines(c(R.version.string,
             paste("picante", packageVersion("picante")),
             paste("iCAMP", packageVersion("iCAMP")),
             paste("NST", packageVersion("NST")),
             paste("vegan", packageVersion("vegan"))),
           file.path(out, "versions.txt"))
