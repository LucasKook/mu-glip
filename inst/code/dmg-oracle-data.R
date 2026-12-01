### Oracle-corruption experiment (E1): prepare one corrupted oracle bank
### Shared by local runs and server tasks (see dmg-oracle-server.R).
### Source dmg-corrupted-pval.R, dmg-evaluation.R, dmg-test-decisions.R and
### dmg-paired-learning.R first; this file only defines helpers.
### The p-values are binary oracle decisions, not calibrated statistical tests.

# ---- Helpers -----------------------------------------------------------------

# Draw the graph for one design row, compute its full oracle bank and corrupt
# it. Returns graph, oracle bank, corrupted tests and the corruption record.
dmg_oracle_data <- function(row) {
  V <- paste0("X", seq_len(row$d))
  set.seed(row$graph_seed)
  G <- random_dmg(row$d, row$M1prob, row$M2prob, diag = TRUE, V = V)
  oracle <- dmg_pair_bank(G, row$max_size)
  corruption <- dmg_corrupt(oracle, row$regime, row$rate, row$error_seed)
  list(
    graph = G, oracle = oracle, tests = corruption$tests,
    corruption = corruption, design_row = row, V = V
  )
}

# Replay the oracle bank and corruption of a saved case, check the decision
# table, and return one row of realized corruption counts and rates.
dmg_oracle_audit <- function(case, row) {
  oracle <- dmg_pair_bank(case$graph, row$max_size)
  if (!identical(case$oracle, oracle)) stop("Oracle graph/bank mismatch")
  expected <- dmg_corrupt(oracle, row$regime, row$rate, row$error_seed)
  if (!identical(case$corruption, expected) ||
      !identical(case$tests, expected$tests)) {
    stop("Corruption evidence does not replay")
  }
  dmg_test_decisions(case$tests, case$V, .01, "none", row$max_size)
  eligible <- sum(expected$eligible)
  flipped <- sum(expected$flipped)
  data.frame(
    n_queries = nrow(oracle),
    eligible_queries = eligible,
    flipped_queries = flipped,
    fp = sum(expected$flipped & oracle$p.value == 1L),
    fn = sum(expected$flipped & oracle$p.value == 0L),
    realized_eligible_rate = if (eligible) flipped / eligible else NA_real_,
    realized_all_fraction = flipped / nrow(oracle)
  )
}

# Create (or validate and optionally replay) the checkpoint for one oracle
# bank under data_root/<data_id>, guarded by a source manifest and a lock.
# Returns the case invisibly.
dmg_oracle_prepare <- function(row, data_root, replay = FALSE) {
  sources <- c(
    "inst/code/dmg-oracle-data.R", "inst/code/dmg-oracle-design.R",
    "inst/code/dmg-corrupted-pval.R", "inst/code/dmg-evaluation.R",
    "inst/code/dmg-test-decisions.R", "inst/code/dmg-paired-learning.R",
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    design_row = row,
    source_md5 = tools::md5sum(sources),
    R_version = as.character(getRversion()),
    RNGkind = RNGkind(),
    package_versions = vapply(
      c("muglip", "glip", "igraph"),
      function(p) as.character(utils::packageVersion(p)),
      ""
    )
  )

  # Refuse to mix outputs from different code or configuration.
  out <- file.path(data_root, row$data_id)
  mf <- file.path(out, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Oracle configuration/source mismatch")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty oracle directory without manifest")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  # A lock directory prevents concurrent writers; it is removed on exit.
  lock <- file.path(out, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Oracle bank locked; inspect owner/process")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )

  # Write via a temporary file so a partial checkpoint is never visible.
  atomic <- function(x, path) {
    saveRDS(x, paste0(path, ".tmp"))
    if (!file.rename(paste0(path, ".tmp"), path)) {
      stop("Oracle checkpoint failed")
    }
  }
  if (!file.exists(mf)) atomic(manifest, mf)

  target <- file.path(out, "case.rds")
  validation <- file.path(out, "validation.rds")
  if (file.exists(target)) {
    if (!file.exists(validation) && !replay) {
      stop("Missing checksum; use explicit replay")
    }
    if (file.exists(validation) &&
        !identical(readRDS(validation)$case_md5, tools::md5sum(target))) {
      stop("Oracle checksum changed")
    }
    case <- readRDS(target)
    if (!identical(case$design_row, row)) stop("Saved oracle design differs")
    if (replay && !identical(case, dmg_oracle_data(row))) {
      stop("Oracle graph/data replay differs")
    }
  } else {
    case <- dmg_oracle_data(row)
    atomic(case, target)
  }
  audit <- dmg_oracle_audit(case, row)
  atomic(list(case_md5 = tools::md5sum(target), audit = audit), validation)
  invisible(case)
}
