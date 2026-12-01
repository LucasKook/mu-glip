### DMG server workflow: prebuild the data-independent constraint matrices for
### every agreed (d, max_size) key before parallel fits, so concurrent jobs
### only read a validated, complete cache.
### Usage:
###   Rscript inst/code/dmg-server-cache.R <cache_dir> [d:max_size]
### No optimization or license-server call; the optional key builds one entry
### (useful for local checks). The manifest records file checksums.

### CLI-ARGS
args <- commandArgs(trailingOnly = TRUE)
# args[1] cache directory, args[2] optional "d:max_size" key
if (!length(args) %in% c(1L, 2L)) {
  stop("Expected cache directory and optional d:max_size")
}

devtools::load_all()

# Agreed dimension/conditioning keys: full learning d3-5 and weak learning
# (|Z| <= 1) d4-8 and d10 (d3 with |Z| <= 1 is full learning).
keys <- data.frame(
  d = c(3L, 4L, 5L, 4L, 5L, 6L, 7L, 8L, 10L),
  max_size = c(1L, 2L, 3L, 1L, 1L, 1L, 1L, 1L, 1L)
)
if (length(args) == 2L) {
  index <- match(args[2L], paste(keys$d, keys$max_size, sep = ":"))
  if (is.na(index)) stop("Unknown agreed dimension/conditioning key")
  keys <- keys[index, , drop = FALSE]
}

### Output
cache <- args[1L]
mf <- file.path(cache, "cache-manifest.rds")
# Cache keys do not include code, so tie the cache to the optimizer source.
identity <- list(
  optimizer_md5 = tools::md5sum("R/dmg_optim.R"),
  R_version = as.character(getRversion()),
  Matrix_version = as.character(packageVersion("Matrix"))
)
if (file.exists(mf) && !identical(readRDS(mf)$identity, identity)) {
  stop("Cache source/version mismatch")
}
if (dir.exists(cache) &&
    length(list.files(cache, all.files = TRUE, no.. = TRUE)) &&
    !file.exists(mf)) {
  stop("Nonempty unmanaged cache; use a fresh cache directory")
}
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
lock <- file.path(cache, ".building")
if (!dir.create(lock, showWarnings = FALSE)) {
  stop("Cache build already locked; inspect owner/process")
}

# ---- Build -------------------------------------------------------------------

# Use a function so lock cleanup also runs on failure.
run <- function() {
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )
  old_files <- if (file.exists(mf)) readRDS(mf)$files else character()
  if (length(old_files) &&
      !identical(tools::md5sum(names(old_files)), old_files)) {
    stop("Existing cache checksum mismatch")
  }
  if (!file.exists(mf)) {
    saveRDS(list(identity = identity, files = character()), mf)
  }
  for (i in seq_len(nrow(keys))) {
    d <- keys$d[i]
    cap <- keys$max_size[i]
    V <- paste0("X", seq_len(d))
    # Any graph gives the complete query bank; use self-edges only.
    E <- diag(d)
    dimnames(E) <- list(V, V)
    tests <- compute_oracle_separations_summary_graph(
      list(M1 = E, M2 = E), cap, method = "brute"
    )
    invisible(dmg_optim(
      tests, d = d, max_size = cap, V = V, cache = TRUE,
      cache_dir = cache, return_model_only = TRUE
    ))
    cat("Cache ready:", d, cap, "\n")
  }
  paths <- list.files(
    cache, pattern = "^(lhs|rhs|dmin|bmin|lmin)dim", full.names = TRUE
  )
  saveRDS(
    list(identity = identity, files = tools::md5sum(paths)),
    paste0(mf, ".tmp")
  )
  if (!file.rename(paste0(mf, ".tmp"), mf)) {
    stop("Could not checkpoint cache manifest")
  }
}
run()
