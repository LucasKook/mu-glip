### Full-conditioning Granger baseline on the finite-sample VAR(1) panel.
### X_i -> X_j iff the F-test of the lags of X_i, given the lags of all other
### processes (the query with C = V \ {i}), rejects at alpha = .01; no
### bidirected edges (the baseline assumes causal sufficiency). Like mu-GLIP and
### mu-FCI, the graph is replaced by the greatest element of its class before
### scoring (SHD against the greatest element of the true class; SEP is
### unchanged); the SHD of the raw graph is kept as granger_shd_raw. The data are regenerated with dmg-server-prepare.R from the paper's
### design; the mu-FCI graph is rebuilt from them and checked against the
### stored paper scores.
### Usage (repo root):
###   Rscript inst/code/dmg-granger-baseline.R <data_root> <paper_root> <out_dir> \
###     [cores] [M2prob]
### With M2prob given, only cases of that design are scored (all of them must
### have regenerated data).

devtools::load_all(quiet = TRUE)
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-fit-case.R")) {
  source(file.path("inst/code", f))
}
args <- commandArgs(trailingOnly = TRUE)
data_root <- args[1]
paper_root <- args[2]
out <- args[3]
cores <- if (length(args) >= 4) as.integer(args[4]) else 8L
alpha <- .01
dir.create(out, recursive = TRUE, showWarnings = FALSE)

methods <- read.csv(file.path(paper_root, "analysis-selected/methods.csv"),
                    stringsAsFactors = FALSE)
methods <- methods[methods$scope == "full" & methods$profile == "primary", ]
if (length(args) >= 5) methods <- methods[methods$M2prob == as.numeric(args[5]), ]
ids <- unique(methods$data_id)

rows <- parallel::mclapply(ids, function(id) {
  x <- readRDS(file.path(data_root, id, "case.rds"))
  V <- rownames(x$graph$M1)
  d <- length(V)
  tests <- x$tests[, c("from", "to", "given", "p.value", "size", "weight")]
  target <- dmg_reference_target(x$graph, V, d - 2L)

  # Full-conditioning Granger graph.
  full <- tests[tests$size == d - 2L, ]
  G <- list(M1 = diag(d), M2 = diag(d))
  dimnames(G$M1) <- dimnames(G$M2) <- list(V, V)
  G$M1[cbind(full$from, full$to)] <- as.numeric(full$p.value <= alpha)
  raw <- dmg_target_scores(G, target, d - 2L)
  Gmax <- find_max_dmg(G, d - 2L)
  sc <- dmg_target_scores(Gmax, target, d - 2L)
  stopifnot(abs(sc$sep - raw$sep) < 1e-12)

  # mu-FCI rebuilt from the regenerated tests (check of the regeneration).
  prep <- dmg_prepare_pair(tests, V, alpha, "none")
  pc <- dmg_target_scores(prep$pc, target, d - 2L)
  data.frame(data_id = id, granger_shd = sc$shd, granger_sep = sc$sep,
             granger_shd_raw = raw$shd, granger_edges = sum(G$M1) - d,
             pc_shd_rebuilt = pc$shd, pc_sep_rebuilt = pc$sep)
}, mc.cores = cores)
bad <- vapply(rows, inherits, TRUE, "try-error")
if (any(bad)) stop("Failed: ", paste(ids[bad], collapse = ", "))
gr <- do.call(rbind, rows)

wide <- function(m) {
  z <- methods[methods$method == m, c("data_id", "d", "n", "M2prob", "shd", "sep")]
  names(z)[5:6] <- paste0(tolower(m), "_", c("shd", "sep"))
  z
}
res <- merge(merge(wide("GLIP"), wide("PC")[, c("data_id", "pc_shd", "pc_sep")],
                   by = "data_id"), gr, by = "data_id")
check <- c(cases = nrow(res),
           pc_sep_mismatch = sum(abs(res$pc_sep - res$pc_sep_rebuilt) > 1e-12),
           pc_shd_mismatch = sum(res$pc_shd != res$pc_shd_rebuilt))
print(check)
stopifnot(nrow(res) == length(ids), check[["pc_sep_mismatch"]] == 0L,
          check[["pc_shd_mismatch"]] == 0L)

se <- function(x) sd(x) / sqrt(length(x))
summ <- do.call(rbind, lapply(split(res, list(res$M2prob, res$d, res$n)), function(z) {
  data.frame(design = ifelse(z$M2prob[1] == 0, "fully observed", "partially observed"),
             d = z$d[1], n = z$n[1], graphs = nrow(z),
             sep_glip = mean(z$glip_sep), sep_fci = mean(z$pc_sep),
             sep_granger = mean(z$granger_sep), se_granger = se(z$granger_sep),
             shd_glip = mean(z$glip_shd), shd_fci = mean(z$pc_shd),
             shd_granger = mean(z$granger_shd), shd_granger_raw = mean(z$granger_shd_raw),
             glip_better = sum(z$glip_sep < z$granger_sep),
             glip_worse = sum(z$glip_sep > z$granger_sep))
}))
summ <- summ[order(summ$design, summ$d, summ$n), ]
print(summ, digits = 3)
write.csv(res, file.path(out, "per-case.csv"), row.names = FALSE)
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
