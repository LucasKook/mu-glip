### Beijing air quality (E3): the four-process subsets of the variable-subset
### stability analysis. Subset s01 is the default PM2.5, NO2, TEMP, WSPM. The
### first draw (seed 2026, 49 subsets uniformly without replacement from the
### other subsets of ten candidates) included SO2; SO2 was then dropped (an
### 18-day gap leaves 29 of the 62 windows incomplete). The subsets of that draw
### without SO2 keep their IDs; those with SO2 are replaced by draws from the
### unused SO2-free subsets (seed 2027), with IDs from s51 on. Together this is
### a uniform sample of the 126 subsets of the nine candidates (plus s01).
### Variables keep the candidate order.
### Usage: Rscript inst/code/beijing-subsets.R <out_dir> [number_of_subsets]
### Writes subsets.csv (subset_id, vars) and per-variable counts; no data or
### fitting.

# ---- Helpers -----------------------------------------------------------------

# The subset table: n subsets including the default one as s01.
beijing_subsets <- function(n = 50L, seed = 2026L, replace_seed = 2027L) {
  first_pool <- vapply(combn(beijing_audit_vars, 4L, simplify = FALSE), paste, "",
                       collapse = ",")
  default <- paste(beijing_default_vars, collapse = ",")
  if (n < 1L || n > 50L || n != as.integer(n)) stop("Invalid number of subsets")
  set.seed(seed)
  first <- c(default, sample(setdiff(first_pool, default), n - 1L))
  ids <- sprintf("s%02d", seq_along(first))
  ok <- !grepl("(^|,)SO2(,|$)", first)
  pool <- vapply(combn(beijing_candidate_vars, 4L, simplify = FALSE), paste, "",
                 collapse = ",")
  set.seed(replace_seed)
  extra <- sample(setdiff(pool, first[ok]), sum(!ok))
  data.frame(subset_id = c(ids[ok], sprintf("s%02d", 50L + seq_along(extra))),
             vars = c(first[ok], extra))
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  source("inst/code/beijing-daily-windows.R")
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 1:2) stop("Expected output directory and optional number of subsets")
  out <- args[1L] # output directory
  n <- if (length(args) == 2L) as.integer(args[2L]) else 50L # number of subsets

  ### Output
  subsets <- beijing_subsets(n)
  path <- file.path(out, "subsets.csv")
  if (file.exists(path) && !identical(read.csv(path, stringsAsFactors = FALSE), subsets)) {
    stop("Existing subsets.csv differs; use a new output directory")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(subsets, path, row.names = FALSE)
  counts <- table(factor(unlist(strsplit(subsets$vars, ",")), levels = beijing_candidate_vars))
  write.csv(data.frame(variable = names(counts), subsets = as.integer(counts)),
            file.path(out, "variable-counts.csv"), row.names = FALSE)
  cat(nrow(subsets), "subsets of", choose(length(beijing_candidate_vars), 4L), "\n")
  print(counts)
}
