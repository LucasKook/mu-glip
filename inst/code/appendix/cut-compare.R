### Cut encoding versus the min-length encoding on the robustness experiment
### (Appendix "The Cut Encoding"): certification at d = 5, fits that the
### min-length encoding left uncertified, and whether its incumbent was optimal.
### Usage (from the package root):
###   Rscript inst/code/appendix/cut-compare.R <cut_E1.csv> <e1_methods.csv> <out_dir>
###   (cut_E1.csv from reproduce/cut.sh, e1_methods.csv = runs/e1/analysis-selected/methods.csv)
###   Rscript inst/code/appendix/cut-compare.R <out_dir>/e1-paired.csv <out_dir>
###   (summary only, from a saved paired table, e.g. results/cut/e1-paired.csv)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 3L) {
  ct <- read.csv(args[1], stringsAsFactors = FALSE)
  pp <- read.csv(args[2], stringsAsFactors = FALSE)
  stopifnot(all(is.na(ct$error)))
  ct <- ct[ct$method == "GLIP", ]
  pp <- pp[pp$method == "GLIP" & pp$profile == "primary", ]
  ct$case_id <- sub("_primary$", "", ct$case_id)
  pp$case_id <- sub("_primary$", "", pp$case_id)
  keep <- c("case_id", "loss", "status", "runtime")
  m <- merge(ct[, keep], pp[, c(keep, "d")], by = "case_id", suffixes = c("_cut", "_minlength"))
  stopifnot(nrow(m) == nrow(pp))
  out <- args[3]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(m[order(m$case_id), ], file.path(out, "e1-paired.csv"), row.names = FALSE)
} else if (length(args) == 2L) {
  m <- read.csv(args[1], stringsAsFactors = FALSE)
  out <- args[2]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
} else stop("See the usage in the header")
m$cert_cut <- m$status_cut == "OPTIMAL"
m$cert_min <- m$status_minlength == "OPTIMAL"
both <- m$cert_cut & m$cert_min
stopifnot(all(abs(m$loss_cut[both] - m$loss_minlength[both]) < 1e-6))
s <- do.call(rbind, lapply(split(m, m$d), function(z) data.frame(
  d = z$d[1], fits = nrow(z), certified_cut = sum(z$cert_cut),
  certified_minlength = sum(z$cert_min),
  minlength_uncertified_now_certified = sum(!z$cert_min & z$cert_cut),
  minlength_incumbent_not_optimal = sum(!z$cert_min & z$cert_cut &
                                          z$loss_cut < z$loss_minlength - 1e-6),
  median_runtime_cut = median(z$runtime_cut),
  median_runtime_minlength = median(z$runtime_minlength))))
write.csv(s, file.path(out, "summary.csv"), row.names = FALSE)
print(s, row.names = FALSE)
