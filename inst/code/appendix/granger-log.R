### mu-GLIP with log weights w_q = -log2(p_q) + 0.1 on the VAR(1) panels of the
### Granger baseline (appendix "A full-conditioning Granger baseline", column
### "log"): same F-tests, alpha .01, mu-FCI warm start, 300 s, 3 threads.
### Usage (package root):
###   Rscript inst/code/appendix/granger-log.R fit <out_dir> <data_root> <data_id>
###   Rscript inst/code/appendix/granger-log.R summary <out_dir>
### Build the constraint caches first (keys 3:1, 4:2, 5:3):
###   Rscript inst/code/dmg-server-cache.R <out_dir>/constraint-cache <key>

args <- commandArgs(trailingOnly = TRUE)
out <- args[2]
if (args[1] == "summary") {
  f <- list.files(file.path(out, "fits"), pattern = "rds$", full.names = TRUE)
  s <- do.call(rbind, lapply(f, function(x) readRDS(x)$summary))
  stopifnot(!anyDuplicated(s$data_id), !anyNA(s$sep))
  print(table(s$status))
  s$bid <- sub("^d[0-9]_bid([0-9p]+)_.*", "\\1", s$data_id)
  s$design <- c("0" = "fully", "0p1" = "partially, 0.1", "0p3" = "partially, 0.3")[s$bid]
  write.csv(s, file.path(out, "results.csv"), row.names = FALSE)
  summ <- aggregate(cbind(sep_log = sep, shd_log = shd) ~ design + d + n, s, mean)
  summ$graphs <- aggregate(sep ~ design + d + n, s, length)$sep
  print(summ, digits = 3)
  write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
  quit(save = "no")
}

devtools::load_all(quiet = TRUE)
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-fit-case.R")) {
  source(file.path("inst/code", f))
}
data_root <- args[3]
id <- args[4]
dir.create(file.path(out, "fits"), recursive = TRUE, showWarnings = FALSE)
path <- file.path(out, "fits", paste0(id, ".rds"))
if (file.exists(path)) quit(save = "no")
x <- readRDS(file.path(data_root, id, "case.rds"))
V <- rownames(x$graph$M1)
d <- length(V)
tests <- x$tests[, c("from", "to", "given", "p.value", "size", "weight")]
prep <- dmg_prepare_pair(tests, V, .01, "none")
fit <- dmg_solve_pair(prep,
  list(TimeLimit = 300, Threads = 3L, Seed = 1L, MIPGap = 0, MIPGapAbs = 0),
  file.path(out, "constraint-cache"), "log_mismatch")
target <- dmg_reference_target(x$graph, V, d - 2L)
sc <- if (!is.null(fit$glip)) {
  dmg_target_scores(fit$glip, target, d - 2L)
} else {
  list(sep = NA, shd = NA)
}
fit$summary <- data.frame(data_id = id, d = d, n = x$config$n,
  status = if (is.null(fit$solver)) NA else fit$solver$status,
  runtime = if (is.null(fit$solver)) NA else fit$solver$runtime,
  log_loss = fit$glip_loss, pc_log_loss = fit$pc_loss,
  sep = sc$sep, shd = sc$shd)
saveRDS(fit, paste0(path, ".tmp"))
file.rename(paste0(path, ".tmp"), path)
