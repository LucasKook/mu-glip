### Summary and TeX table of the nonlinear GCM experiment (appendix "Nonlinear
### dynamics and a nonparametric test"). Input: results.csv of
### inst/code/dmg-gcm-nonlinear.R. Output: <out_dir>/summary.csv, table.tex.
### Usage (package root):
###   Rscript inst/code/appendix/gcm-table.R <results.csv> <out_dir>
### Error rates are averaged over the graphs on which they are defined (a graph
### without separations or without dependences has no type I or type II rate).

args <- commandArgs(trailingOnly = TRUE)
dir <- args[2]
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
r <- read.csv(args[1], stringsAsFactors = FALSE)
stopifnot(!anyNA(r$sep), all(r$status[r$method == "GLIP"] %in% "OPTIMAL"))
key <- c("d", "M2prob", "n")
se <- function(x) sd(x) / sqrt(length(x))
cells <- split(r, r[key], drop = TRUE)
summ <- do.call(rbind, lapply(cells, function(z) {
  g <- function(tt, m, v) z[[v]][z$test == tt & z$method == m]
  data.frame(
    design = ifelse(z$M2prob[1] == 0, "fully", "partially"), d = z$d[1],
    n = z$n[1], graphs = sum(z$test == "gcm" & z$method == "GLIP"),
    gcm_type1 = mean(g("gcm", "GLIP", "type1"), na.rm = TRUE),
    gcm_type2 = mean(g("gcm", "GLIP", "type2"), na.rm = TRUE),
    gcm_sep_glip = mean(g("gcm", "GLIP", "sep")), gcm_sep_fci = mean(g("gcm", "PC", "sep")),
    gcm_diff_se = se(g("gcm", "GLIP", "sep") - g("gcm", "PC", "sep")),
    gcm_better = sum(g("gcm", "GLIP", "sep") < g("gcm", "PC", "sep")),
    gcm_worse = sum(g("gcm", "GLIP", "sep") > g("gcm", "PC", "sep")),
    f_type1 = mean(g("f", "GLIP", "type1"), na.rm = TRUE), f_type2 = mean(g("f", "GLIP", "type2"), na.rm = TRUE),
    f_sep_glip = mean(g("f", "GLIP", "sep")), f_sep_fci = mean(g("f", "PC", "sep")))
}))
summ <- summ[order(summ$design, summ$d, summ$n), ]
print(summ, digits = 3)
write.csv(summ, file.path(dir, "summary.csv"), row.names = FALSE)

pair <- function(a, b) {
  s <- formatC(c(a, b), format = "f", digits = 3)
  r <- round(c(a, b), 3)
  if (r[1] != r[2]) s[which.min(r)] <- paste0("\\textbf{", s[which.min(r)], "}")
  s
}
f3 <- function(v) formatC(v, format = "f", digits = 3)
rows <- character()
for (des in unique(summ$design)) {
  z <- summ[summ$design == des, ]
  for (k in seq_len(nrow(z))) {
    lab <- if (k == 1) sprintf("\\multirow{%d}{*}{%s}", nrow(z), des) else ""
    rows <- c(rows, paste0(paste(c(
      lab, z$d[k], format(z$n[k], big.mark = ","),
      f3(z$gcm_type1[k]), f3(z$gcm_type2[k]), pair(z$gcm_sep_glip[k], z$gcm_sep_fci[k]),
      f3(z$f_type1[k]), f3(z$f_type2[k]), pair(z$f_sep_glip[k], z$f_sep_fci[k])),
      collapse = " & "), " \\\\"))
  }
  if (des != tail(unique(summ$design), 1)) rows <- c(rows, "\\midrule")
}
tex <- c(
  "\\begin{tabular}{lrrrrrrrrrr}",
  "\\toprule",
  " & & & \\multicolumn{4}{c}{GCM test} & \\multicolumn{4}{c}{F-test} \\\\",
  "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}",
  " & & & \\multicolumn{2}{c}{Error rate $\\downarrow$} & \\multicolumn{2}{c}{SEP $\\downarrow$} & \\multicolumn{2}{c}{Error rate $\\downarrow$} & \\multicolumn{2}{c}{SEP $\\downarrow$} \\\\",
  "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}",
  "Design & $d$ & $n$ & I & II & \\muGLIP{} & \\muFCI{} & I & II & \\muGLIP{} & \\muFCI{} \\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(dir, "table.tex"))
