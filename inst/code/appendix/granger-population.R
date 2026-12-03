### Population error of the full-conditioning Granger graph (appendix "A
### full-conditioning Granger baseline"): the oracle decisions (infinite data)
### of the queries with C = V \ {i} on the true graphs of a simulation run.
### Usage (package root):
###   Rscript inst/code/appendix/granger-population.R <data_root> <out_dir> [M2prob=0.3]

devtools::load_all(quiet = TRUE)
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-fit-case.R")) {
  source(file.path("inst/code", f))
}
args <- commandArgs(trailingOnly = TRUE)
data_root <- args[1]
out <- args[2]
bid <- if (length(args) >= 3) as.numeric(args[3]) else .3
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# One series per graph suffices: the oracle does not depend on n.
ids <- list.files(data_root)
ids <- ids[grepl("_n400_", ids) & grepl(paste0("_bid", sub(".", "p", bid, fixed = TRUE), "_"), ids)]
res <- do.call(rbind, parallel::mclapply(ids, function(id) {
  x <- readRDS(file.path(data_root, id, "case.rds"))
  V <- rownames(x$graph$M1)
  d <- length(V)
  target <- dmg_reference_target(x$graph, V, d - 2L)
  o <- x$oracle
  full <- o[o$size == d - 2L, ]
  G <- list(M1 = diag(d), M2 = diag(d))
  dimnames(G$M1) <- dimnames(G$M2) <- list(V, V)
  G$M1[cbind(full$from, full$to)] <- as.numeric(full$p.value <= .01)
  raw <- dmg_target_scores(G, target, d - 2L)
  # Greatest element of the Granger graph's class, as for the other methods.
  sc <- dmg_target_scores(find_max_dmg(G, d - 2L), target, d - 2L)
  data.frame(data_id = id, d = d,
             bidirected = sum(x$graph$M2[upper.tri(x$graph$M2)]),
             sep = sc$sep, shd = sc$shd, shd_raw = raw$shd)
}, mc.cores = 4))
summ <- aggregate(cbind(sep, shd, other_class = sep > 0) ~ d, res, mean)
print(summ, digits = 3)
write.csv(res, file.path(out, "population.csv"), row.names = FALSE)
write.csv(summ, file.path(out, "population-summary.csv"), row.names = FALSE)
