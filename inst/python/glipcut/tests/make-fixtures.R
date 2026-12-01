### Build the pytest fixtures of glipcut from R references (run from the
### repository root; needs the local results in inst/results/encoding-cuts).
### Usage: Rscript inst/python/glipcut/tests/make-fixtures.R
### Writes inst/python/glipcut/tests/fixtures/{oracle-banks,maximal,cases}.json
### - oracle-banks: 120 random DMGs (d = 3..5) with R's brute-force banks
###   (is_mu_separated via compute_oracle_separations_summary_graph)
### - maximal: 80 random DMGs (d = 3..6) with R's find_max_dmg() (closed form,
###   equal to find_max_dmg_legacy() in the package tests)
### - cases: 15 learning problems (d3, d4 corrupted oracles; d5 simulations,
###   one with log weights)
###   with the certified optimal loss of dmg_optim() (60 s, maximality on)
suppressMessages(devtools::load_all(quiet = TRUE))
fx <- "inst/python/glipcut/tests/fixtures"
dir.create(fx, recursive = TRUE, showWarnings = FALSE)
file.copy("inst/results/encoding-cuts/oracle-check/graphs.json",
          file.path(fx, "oracle-banks.json"), overwrite = TRUE)

set.seed(20261113)
mx <- list()
for (d in 3:6) for (r in 1:20) {
  V <- paste0("X", 1:d)
  M1 <- matrix(rbinom(d * d, 1, runif(1, .1, .5)), d); diag(M1) <- 1
  M2 <- matrix(0, d, d); M2[upper.tri(M2)] <- rbinom(d * (d - 1) / 2, 1, runif(1, 0, .4))
  M2 <- M2 + t(M2); diag(M2) <- 1
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  N <- find_max_dmg(list(M1 = M1, M2 = M2))
  mx[[length(mx) + 1]] <- list(d = d, M1 = unname(M1), M2 = unname(M2),
                               max_M1 = unname(N$M1), max_M2 = unname(N$M2))
}
jsonlite::write_json(mx, file.path(fx, "maximal.json"), auto_unbox = TRUE)

### learning cases: d3 (member run rows 1-6), d4 (rows 1-6), d5 E2 (rows 43, 45)
cases <- list()
add <- function(run, rows, results) {
  man <- read.csv(file.path(run, "manifest.csv"))
  res <- read.csv(results)
  for (row in rows) {
    j <- jsonlite::fromJSON(file.path(run, "cut", sprintf("%03d.json", row)), simplifyVector = FALSE)
    r <- res[res$row == row & res$status == "OPTIMAL", ]
    stopifnot(nrow(r) >= 1)
    j$max_size <- man$max_size[row]
    j$case <- man$case[row]
    j$r_optimal_loss <- r$objval[1]
    cases[[length(cases) + 1]] <<- j
  }
}
add("inst/results/encoding-cuts/member/run-20261113", 1:6,
    (function() { x <- read.csv("inst/results/encoding-cuts/member/run-20261113/results.csv")
      f <- tempfile(fileext = ".csv"); write.csv(x[x$variant == "maximal", ], f, row.names = FALSE); f })())
add("inst/results/encoding-cuts/run-20261113", c(1:6, 43, 44, 45),
    (function() { x <- read.csv("inst/results/encoding-cuts/run-20261113/results.csv")
      f <- tempfile(fileext = ".csv"); write.csv(x[x$variant == "base", ], f, row.names = FALSE); f })())
jsonlite::write_json(cases, file.path(fx, "cases.json"), auto_unbox = TRUE, digits = NA)
cat(length(mx), "maximal fixtures,", length(cases), "cases\n")
