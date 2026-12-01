### F-test quality under the large-radius VAR(p) panels (E2, r = .95, latent
### design with bidirected probability .1): graphs 1-10,
### d = 3-5, both designs, n = 400/1600/6400, VAR(1)-VAR(4) at radius .95, the same seeds
### as the E2 design. Prepares data and tests only (no graph learning) and
### splits the disagreement with the oracle at alpha .01 into missed
### dependences (FN, among oracle-dependent queries) and false rejections (FP,
### among oracle-separated queries) (Appendix B.2 of the paper).
###   Rscript inst/code/appendix/test-quality.R <out_dir> [cores]
suppressMessages(devtools::load_all(quiet = TRUE))
for (f in c("dmg-dgp.R", "dmg-evaluation.R", "dmg-test-decisions.R",
            "dmg-case-preparation.R")) source(file.path("inst/code", f))
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
if (is.na(out)) stop("Usage: Rscript inst/code/appendix/test-quality.R <out_dir> [cores]")
cores <- if (length(args) > 1L) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(graph_id = 1:10, d = 3:5, M2prob = c(0, .1),
                    n = c(400L, 1600L, 6400L), radius = .95, p = 1:4,
                    KEEP.OUT.ATTRS = FALSE)
rows <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  config <- list(d = g$d, n = g$n, graph_seed = 10000L + 1000L * g$graph_id + 1L,
    data_seed = 600000L + g$graph_id, M1prob = .3, M2prob = g$M2prob,
    dgp_radius = g$radius, coef_seed = 700000L + g$graph_id, coef_low = .2,
    coef_high = .8, noise_sd = 1, burnin = 200L, test_lags = 1:10, alpha = .01,
    take_diff = "none", p_adjust_method = "none", max_size = g$d - 2L)
  if (g$p > 1L) config$dgp_lag_weights <- rep(1 / g$p, g$p)
  case <- dmg_prepare_case(config)
  key <- function(x) paste(x$from, x$to, x$given)
  sep <- case$oracle$p.value[match(key(case$tests), key(case$oracle))] == 1
  reject <- case$tests$p.value <= .01
  cbind(g, queries = length(sep), separated = sum(sep),
        fn = sum(!sep & !reject), fp = sum(sep & reject),
        disagreement = case$test_error$sep, rho = case$full_system_rho)
}, mc.cores = cores)
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "cases.csv"), row.names = FALSE)
stopifnot(nrow(res) == nrow(grid), all(abs(res$rho - res$radius) < 1e-9))

# Rates pooled over graphs: FN among dependent, FP among separated queries.
cols <- c("radius", "p", "d", "M2prob", "n", "queries", "separated", "fn", "fp")
summary <- aggregate(cbind(queries, separated, fn, fp) ~ radius + p + d + M2prob + n,
                     res[cols], sum)
summary$fn_rate <- summary$fn / (summary$queries - summary$separated)
summary$fp_rate <- ifelse(summary$separated > 0, summary$fp / summary$separated, NA)
summary <- summary[order(summary$M2prob, summary$d, summary$n, summary$p), ]
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
print(summary[c("radius", "p", "d", "M2prob", "n", "fn_rate", "fp_rate")], digits = 2,
      row.names = FALSE)
