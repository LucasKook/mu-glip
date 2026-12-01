### Size of GLIP's mixed-integer encoding (dmg_optim) as a function of the
### number of processes d and the conditioning limit m = max_size: numbers of
### tests, variables (binary/integer/continuous), linear constraints and
### general (min) constraints, in closed form from the dimensions used in
### R/dmg_optim.R. No solving and no timing. Full learning uses m = d - 2 with
### maximality constraints; weak learning uses m = 1 without them (as in E2).
### Usage:
###   Rscript inst/code/dmg-encoding-size.R <out_dir> [verify]
### Writes sizes.csv (closed form, full learning d = 3..12, weak learning
### d = 3..30). With "verify", also builds the models (return_model_only) for
### small d and checks every count against the built model (verify.csv; this
### also records the number of nonzeros of the constraint matrix).

# Closed-form model size; mirrors the dimension block of dmg_optim().
dmg_encoding_size <- function(d, m, maximal = m == d - 2) {
  s <- function(n, k) sum(choose(n, 0:k)) # sum_{j<=k} choose(n, j)
  mm <- m + 1 # conditioning sets include the target process
  n_C <- s(d, mm)
  n_z <- d^2 * n_C
  n_d <- d^2
  n_b <- d * (d - 1) / 2 + d
  nI1 <- d^2 * s(d - 1, mm)
  nI2 <- d^3 * s(d - 1, mm)
  nI3 <- d * (d - 1) * d^2 * s(d - 2, mm - 1)
  nI4 <- d * (d - 1) * d * s(d - 2, mm) + d^2 * s(d - 1, mm)
  nI7 <- d^3 * s(d - 1, mm - 1)
  ncd <- nI2 + nI3 + nI4
  ncb <- 2 * nI7
  n_lc <- nI1 + nI2 + nI3 + nI4 + nI1 + nI7
  data.frame(
    d = d, m = m, learning = if (maximal) "full" else "weak",
    tests = d * (d - 1) * s(d - 2, m),
    edge_binaries = n_d + n_b,
    binaries = n_z + n_d + n_b,
    integers = ncd + ncb + n_z + n_lc,
    continuous = n_z,
    variables = 2 * n_z + n_d + n_b + ncd + ncb + n_z + n_lc,
    linear = 2 * n_z + ncd + ncb + 2 * d + n_z + 2 * n_z + n_lc,
    general = nI1 + if (maximal) d * (d - 1) + d * (d - 1) / 2 else 0
  )
}

# Build the model (no solving) and count, for checking the closed form.
dmg_encoding_built <- function(d, m, maximal) {
  V <- letters[seq_len(d)]
  M <- diag(1, d)
  dimnames(M) <- list(V, V)
  tests <- compute_oracle_separations_summary_graph(list(M1 = M, M2 = M), m, method = "brute")
  tests$p.value <- .5
  model <- utils::capture.output(mod <- dmg_optim(
    tests, d = d, max_size = m, V = V, cache = FALSE, return_model_only = TRUE,
    maximal_element_only = maximal,
    gurobi_args = list(PoolSolutions = 1, PoolSearchMode = 0)
  ))
  data.frame(
    d = d, m = m, learning = if (maximal) "full" else "weak", tests = nrow(tests),
    binaries = sum(mod$vtype == "B"), integers = sum(mod$vtype == "I"),
    continuous = sum(mod$vtype == "C"), variables = length(mod$obj),
    linear = nrow(mod$A), general = length(mod$genconmin),
    nonzeros = Matrix::nnzero(mod$A),
    general_terms = sum(vapply(mod$genconmin, function(x) length(x$vars), 1L))
  )
}

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) %in% 1:2)
  out <- args[1L]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  sizes <- rbind(
    do.call(rbind, lapply(3:12, function(d) dmg_encoding_size(d, d - 2, TRUE))),
    do.call(rbind, lapply(3:30, function(d) dmg_encoding_size(d, 1, FALSE)))
  )
  write.csv(sizes, file.path(out, "sizes.csv"), row.names = FALSE)
  if (length(args) == 2L && args[2L] == "verify") {
    suppressMessages(devtools::load_all(quiet = TRUE))
    cases <- rbind(data.frame(d = 3:6, m = 1:4, maximal = TRUE),
                   data.frame(d = 4:8, m = 1, maximal = FALSE))
    built <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
      dmg_encoding_built(cases$d[i], cases$m[i], cases$maximal[i])
    }))
    closed <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
      dmg_encoding_size(cases$d[i], cases$m[i], cases$maximal[i])
    }))
    cols <- c("tests", "binaries", "integers", "continuous", "variables", "linear", "general")
    ok <- all(as.matrix(built[cols]) == as.matrix(closed[cols]))
    write.csv(built, file.path(out, "verify.csv"), row.names = FALSE)
    cat("closed form equals built model in all", nrow(cases), "cases:", ok, "\n")
    if (!ok) stop("Closed-form counts differ from the built models")
  }
  print(sizes[c("d", "learning", "tests", "variables", "linear", "general")], row.names = FALSE)
}
