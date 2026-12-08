### Graphs with one large district (appendix "A full-conditioning Granger
### baseline", rows "district" of the Granger table). Full learning, d = 3, 4, 5:
### sparse directed part (each ordered pair i -> j with probability 0.15,
### self-loops always) and one district of size s (bidirected path through s
### random processes, one latent process per bidirected edge);
### (d, s) = (3, 3), (4, 3), (4, 4), (5, 3), (5, 5). VAR(1) with spectral
### radius 0.95 as in the panels of e2.sh (coefficients U[0.2, 0.8], random
### signs, positive own lags), unit noise, burn-in 200, n = 400, 1600, 6400,
### 25600 (nested prefixes), 50 graphs per design: 1,000 cases.
### Methods, all from the same F-tests (lags 1-10, alpha 0.01): the
### full-conditioning Granger graph, mu-FCI, mu-GLIP with constant and with log
### weights (mu-FCI warm start, 300 s, THREADS threads, default 4), and the
### Granger graph from oracle decisions (n = infinity). Every graph is replaced
### by the greatest element of its class; SEP/SHD against the greatest element
### of the true class.
### Usage (package root):
###   Rscript inst/code/appendix/granger-district.R design  <out_dir>
###   Rscript inst/code/appendix/granger-district.R prepare <out_dir> <data_id>
###   Rscript inst/code/appendix/granger-district.R fit     <out_dir> <data_id>
###   Rscript inst/code/appendix/granger-district.R summary <out_dir>
### Build the constraint caches before parallel fits (keys 3:1, 4:2, 5:3):
###   Rscript inst/code/dmg-server-cache.R <out_dir>/constraint-cache <key>

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
out <- args[2]
alpha <- .01

# ---- Design ------------------------------------------------------------------

if (mode == "design") {
  ds <- data.frame(d = c(3L, 4L, 4L, 5L, 5L), s = c(3L, 3L, 4L, 3L, 5L))
  g <- merge(ds, expand.grid(graph_id = 1:50, n = c(400L, 1600L, 6400L, 25600L)))
  g$p_dir <- .15
  off <- g$s + 10L * (5L - g$d)
  g$graph_seed <- 80000L + 1000L * g$graph_id + off
  g$data_seed <- 610000L + 100L * g$graph_id + off
  g$coef_seed <- 710000L + 100L * g$graph_id + off
  g$data_id <- sprintf("d%d_s%d_g%02d_n%d", g$d, g$s, g$graph_id, g$n)
  g <- g[order(-g$n, -g$d, g$s, g$graph_id),
         c("data_id", "d", "s", "p_dir", "graph_id", "n", "graph_seed", "data_seed",
           "coef_seed")]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(g, file.path(out, "design.csv"), row.names = FALSE)
  cat(nrow(g), "cases\n")
  quit(save = "no")
}

# ---- Summary -----------------------------------------------------------------

if (mode == "summary") {
  design <- read.csv(file.path(out, "design.csv"))
  f <- file.path(out, "fits", paste0(design$data_id, ".rds"))
  cat(sum(file.exists(f)), "of", nrow(design), "cases fitted\n")
  sc <- do.call(rbind, lapply(f[file.exists(f)], function(p) readRDS(p)$scores))
  write.csv(sc, file.path(out, "per-case.csv"), row.names = FALSE)
  w <- reshape(sc[, c("data_id", "d", "s", "n", "method", "sep", "shd")],
               idvar = c("data_id", "d", "s", "n"), timevar = "method", direction = "wide")
  st <- reshape(sc[sc$method %in% c("glip_const", "glip_log"), c("data_id", "method", "status")],
                idvar = "data_id", timevar = "method", direction = "wide")
  w <- merge(w, st)
  se <- function(v) sd(v) / sqrt(length(v))
  s <- do.call(rbind, lapply(split(w, list(w$d, w$s, w$n), drop = TRUE), function(z) data.frame(
    d = z$d[1], s = z$s[1], n = z$n[1], graphs = nrow(z),
    sep_glip = mean(z$sep.glip_const), sep_log = mean(z$sep.glip_log),
    sep_fci = mean(z$sep.fci), sep_granger = mean(z$sep.granger),
    sep_floor = mean(z$sep.granger_oracle),
    se_glip = se(z$sep.glip_const), se_granger = se(z$sep.granger),
    shd_glip = mean(z$shd.glip_const), shd_log = mean(z$shd.glip_log),
    shd_fci = mean(z$shd.fci), shd_granger = mean(z$shd.granger),
    glip_better = sum(z$sep.glip_const < z$sep.granger),
    glip_worse = sum(z$sep.glip_const > z$sep.granger),
    log_better = sum(z$sep.glip_log < z$sep.granger),
    log_worse = sum(z$sep.glip_log > z$sep.granger),
    certified_const = sum(z$status.glip_const == "OPTIMAL", na.rm = TRUE),
    certified_log = sum(z$status.glip_log == "OPTIMAL", na.rm = TRUE))))
  s <- s[s$graphs > 0, ]
  s <- s[order(s$d, s$s, s$n), ]
  write.csv(s, file.path(out, "summary.csv"), row.names = FALSE)
  print(s, digits = 3, row.names = FALSE)
  quit(save = "no")
}

# ---- One case ----------------------------------------------------------------

suppressMessages(devtools::load_all(quiet = TRUE))
for (f in c("dmg-dgp.R", "dmg-evaluation.R", "dmg-test-decisions.R",
            "dmg-paired-learning.R", "dmg-fit-case.R")) {
  source(file.path("inst/code", f))
}
id <- args[3]
z <- read.csv(file.path(out, "design.csv"))
z <- z[z$data_id == id, ]
stopifnot(nrow(z) == 1L)

# Self-loops on every process; each ordered pair i -> j (i != j) with
# probability p_dir; a bidirected path through s randomly chosen processes in
# random order.
district_dmg <- function(d, p_dir, s, V) {
  M1 <- matrix(stats::runif(d * d) < p_dir, d, d) * 1
  diag(M1) <- 1
  M2 <- diag(d)
  nodes <- sample.int(d, s)
  for (i in seq_len(s - 1L)) {
    M2[nodes[i], nodes[i + 1L]] <- M2[nodes[i + 1L], nodes[i]] <- 1
  }
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  list(M1 = M1, M2 = M2)
}

if (mode == "prepare") {
  path <- file.path(out, "data", id, "case.rds")
  if (file.exists(path)) quit(save = "no")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  V <- paste0("X", seq_len(z$d))
  set.seed(z$graph_seed)
  G <- district_dmg(z$d, z$p_dir, z$s, V)
  set.seed(z$data_seed)
  model <- dgp_radius(G, n = z$n, radius = .95, coef_seed = z$coef_seed,
                      coef_low = .2, coef_high = .8, noise_sd = 1, burnin = 200L,
                      return_model = TRUE)
  rho <- max(Mod(eigen(model$A, only.values = TRUE)$values))
  stopifnot(is.finite(rho), rho < 1, all(is.finite(as.matrix(model$data))))
  oracle <- compute_oracle_separations_summary_graph(G, z$d - 2L, method = "brute")
  tests <- learn_dmg(model$data, lags = 1:10, max_size = z$d - 2L, test = "arima",
    window_size = z$n, type = "disjoint", parallel = FALSE, p.adjust.method = "none",
    alpha = alpha, test_args = list(sample_split = FALSE, regression = "lrm"),
    take_diff = "none", return_tests_only = TRUE)
  res <- list(config = as.list(z), graph = G, A = model$A, V_aug = model$V_aug,
              full_system_rho = rho, oracle = oracle, tests = tests,
              test_error = dmg_test_disagreement(tests, oracle, alpha))
  saveRDS(res, paste0(path, ".tmp"))
  file.rename(paste0(path, ".tmp"), path)
  quit(save = "no")
}

stopifnot(mode == "fit")
threads <- as.integer(Sys.getenv("THREADS", "4"))
path <- file.path(out, "fits", paste0(id, ".rds"))
if (file.exists(path)) quit(save = "no")
dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
x <- readRDS(file.path(out, "data", id, "case.rds"))
V <- rownames(x$graph$M1)
d <- length(V)
tests <- x$tests[, c("from", "to", "given", "p.value", "size", "weight")]
target <- dmg_reference_target(x$graph, V, d - 2L)
# Full-conditioning Granger graph: i -> j iff the test of i given V \ {i}
# rejects; then the greatest element of its class.
granger <- function(t) {
  full <- t[t$size == d - 2L, ]
  G <- list(M1 = diag(d), M2 = diag(d))
  dimnames(G$M1) <- dimnames(G$M2) <- list(V, V)
  G$M1[cbind(full$from, full$to)] <- as.numeric(full$p.value <= alpha)
  find_max_dmg(G, d - 2L)
}
score <- function(G, method) {
  if (is.null(G)) return(data.frame(method = method, sep = NA, shd = NA))
  s <- dmg_target_scores(G, target, d - 2L)
  data.frame(method = method, sep = s$sep, shd = s$shd)
}
prep <- dmg_prepare_pair(tests, V, alpha, "none")
solver <- list(TimeLimit = 300, Threads = threads, Seed = 1L, MIPGap = 0, MIPGapAbs = 0)
cache <- file.path(out, "constraint-cache")
const <- dmg_solve_pair(prep, solver, cache, "unit_mismatch")
logw <- dmg_solve_pair(prep, solver, cache, "log_mismatch")
st <- function(f) if (is.null(f$solver)) NA else f$solver$status
rt <- function(f) if (is.null(f$solver)) NA else f$solver$runtime
sc <- rbind(score(const$glip, "glip_const"), score(logw$glip, "glip_log"),
            score(prep$pc, "fci"), score(granger(tests), "granger"),
            score(granger(x$oracle), "granger_oracle"))
sc <- cbind(data_id = id, d = d, s = x$config$s, n = x$config$n, sc,
            status = c(st(const), st(logw), NA, NA, NA),
            runtime = c(rt(const), rt(logw), NA, NA, NA))
res <- list(scores = sc, const = const, log = logw, threads = threads)
saveRDS(res, paste0(path, ".tmp"))
file.rename(paste0(path, ".tmp"), path)
