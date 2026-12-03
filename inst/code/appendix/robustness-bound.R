### Robustness bound and exact alternatives in the robustness experiment
### (appendices "Robustness and consistency" and "Robustness to test errors").
### Rebuilds the corruption of every fit of e1.sh from its seeds and counts the
### flipped decisions E. For d = 3, 4, D (smallest number of queries on which
### the separation model of another DMG differs from that of the true graph)
### is computed exactly by enumerating all DMGs with loops (2^9 and 2^18).
### Also counts the corrupted sets of tests that equal the separation model of
### another graph (loss 0, SEP > 0). Read-only, no solver.
### Usage (package root):
###   Rscript inst/code/appendix/robustness-bound.R <e1_root> <out_dir> [cores]

devtools::load_all(quiet = TRUE)
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-corrupted-pval.R", "dmg-oracle-data.R")) {
  source(file.path("inst/code", f))
}
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
out <- args[2]
cores <- if (length(args) >= 3) as.integer(args[3]) else 8L
dir.create(out, recursive = TRUE, showWarnings = FALSE)

fits <- read.csv(file.path(root, "design/fits.csv"), stringsAsFactors = FALSE)
fits <- fits[fits$profile == "primary", ]
methods <- read.csv(file.path(root, "analysis-selected/methods.csv"),
                    stringsAsFactors = FALSE)

# ---- Flips per fit -------------------------------------------------------------

fits$graph_key <- paste(fits$d, fits$M2prob, fits$graph_id, sep = "_")
first <- fits[!duplicated(fits$graph_key), ]
truth <- parallel::mclapply(seq_len(nrow(first)), function(i) {
  row <- first[i, ]
  V <- paste0("X", seq_len(row$d))
  set.seed(row$graph_seed)
  G <- random_dmg(row$d, row$M1prob, row$M2prob, diag = TRUE, V = V)
  list(graph = G, oracle = dmg_pair_bank(G, row$max_size))
}, mc.cores = cores)
names(truth) <- first$graph_key
flips <- unlist(parallel::mclapply(seq_len(nrow(fits)), function(i) {
  row <- fits[i, ]
  sum(dmg_corrupt(truth[[row$graph_key]]$oracle, row$regime, row$rate,
                  row$error_seed)$flipped)
}, mc.cores = cores))
g <- methods[methods$method == "GLIP", ]
per <- merge(data.frame(case_id = fits$case_id, graph_key = fits$graph_key,
                        d = fits$d, M2prob = fits$M2prob, flips = flips),
             data.frame(case_id = g$case_id, glip_loss = g$loss, glip_sep = g$sep,
                        glip_certified = g$certified_unit_optimal),
             by = "case_id")
stopifnot(nrow(per) == nrow(fits))
fl <- per[per$flips > 0, ]
alt <- data.frame(flipped_fits = nrow(fl),
                  exact_other = sum(fl$glip_loss == 0 & fl$glip_sep > 0),
                  exact_other_d3 = sum(fl$d == 3 & fl$glip_loss == 0 & fl$glip_sep > 0))
print(alt)

# ---- D for d = 3, 4 ------------------------------------------------------------

model_vec <- function(G, d) {
  z <- mu_connection_bank(G, d - 2L)
  CC <- attr(z, "CC")
  mask <- array(FALSE, dim = dim(z))
  for (k in seq_along(CC)) {
    inC <- logical(d)
    inC[CC[[k]]] <- TRUE
    mask[, , k] <- outer(!inC, inC, "&")
  }
  as.integer(z[mask] > 0)
}
graph_from_bits <- function(b, d) {
  off <- which(row(diag(d)) != col(diag(d)))
  up <- which(upper.tri(diag(d)))
  M1 <- diag(d)
  M2 <- diag(d)
  M1[off] <- bitwAnd(b, bitwShiftL(1L, seq_along(off) - 1L)) > 0
  bb <- bitwShiftR(b, length(off))
  M2[up] <- bitwAnd(bb, bitwShiftL(1L, seq_along(up) - 1L)) > 0
  M2[lower.tri(M2)] <- t(M2)[lower.tri(M2)]
  list(M1 = M1, M2 = M2)
}
models <- lapply(c(3L, 4L), function(d) {
  n_bits <- d * (d - 1) + choose(d, 2)
  vecs <- parallel::mclapply(0:(2^n_bits - 1), function(b) {
    paste(model_vec(graph_from_bits(b, d), d), collapse = "")
  }, mc.cores = cores)
  u <- unique(unlist(vecs))
  M <- do.call(rbind, lapply(strsplit(u, ""), as.integer))
  rownames(M) <- u
  M
})
names(models) <- c("3", "4")
counts <- data.frame(d = 3:4, graphs = c(2^9, 2^18),
                     models = vapply(models, nrow, 1L),
                     queries = vapply(models, ncol, 1L))
print(counts)
small <- first[first$d %in% 3:4, ]
D <- vapply(seq_len(nrow(small)), function(i) {
  row <- small[i, ]
  v <- model_vec(truth[[row$graph_key]]$graph, row$d)
  h <- rowSums(abs(sweep(models[[as.character(row$d)]], 2, v)))
  min(h[h > 0])
}, 1)
graphs <- data.frame(graph_key = small$graph_key, d = small$d, D = D)
print(table(graphs$d, graphs$D))

b <- merge(fl[fl$d %in% 3:4, ], graphs[, c("graph_key", "D")], by = "graph_key")
b$within <- b$flips < b$D / 2
bound <- data.frame(flipped_fits = nrow(b), within = sum(b$within),
                    within_sep_zero = sum(b$within & b$glip_sep == 0),
                    outside = sum(!b$within),
                    outside_sep_zero = sum(!b$within & b$glip_sep == 0))
print(bound)
stopifnot(all(b$glip_sep[b$within & b$glip_certified] == 0))

write.csv(alt, file.path(out, "exact-alternatives.csv"), row.names = FALSE)
write.csv(counts, file.path(out, "models.csv"), row.names = FALSE)
write.csv(graphs, file.path(out, "graphs.csv"), row.names = FALSE)
write.csv(bound, file.path(out, "bound.csv"), row.names = FALSE)
write.csv(b[, c("case_id", "d", "M2prob", "flips", "D", "within", "glip_sep",
                "glip_certified")], file.path(out, "per-fit.csv"), row.names = FALSE)
