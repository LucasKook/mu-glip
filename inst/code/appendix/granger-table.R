### TeX table of the full-conditioning Granger baseline (appendix "A
### full-conditioning Granger baseline"). Inputs: summary.csv of
### dmg-granger-baseline.R for the VAR(1) panel (bidirected .1) and for the
### panel with bidirected .3. Usage (package root):
###   Rscript inst/code/appendix/granger-table.R <summary_bid0p1.csv> <summary_bid0p3.csv> <out.tex>

args <- commandArgs(trailingOnly = TRUE)
x <- read.csv(args[1], stringsAsFactors = FALSE)
x <- x[x$design == "fully observed" | x$design == "partially observed", ]
x$design <- ifelse(x$design == "fully observed", "fully", "partially, 0.1")
# Denser latent design (bidirected .3; inst/results/granger-baseline-var1-bid0p3).
y <- read.csv(args[2], stringsAsFactors = FALSE)
y$design <- "partially, 0.3"
x <- rbind(x, y)
x <- x[order(x$design, x$d, x$n), ]

fmt <- function(v, digits) {
  s <- formatC(v, format = "f", digits = digits)
  r <- round(v, digits)
  best <- r == min(r)
  if (!all(best)) s[best] <- paste0("\\textbf{", s[best], "}")
  s
}
rows <- character()
for (des in unique(x$design)) {
  z <- x[x$design == des, ]
  for (k in seq_len(nrow(z))) {
    sep <- fmt(c(z$sep_glip[k], z$sep_fci[k], z$sep_granger[k]), 3)
    shd <- fmt(c(z$shd_glip[k], z$shd_fci[k], z$shd_granger[k]), 2)
    lab <- if (k == 1) sprintf("\\multirow{%d}{*}{%s}", nrow(z), des) else ""
    rows <- c(rows, paste(c(lab, z$d[k], format(z$n[k], big.mark = ","), sep, shd),
                          collapse = " & "))
    rows[length(rows)] <- paste0(rows[length(rows)], " \\\\")
  }
  if (des != tail(unique(x$design), 1)) rows <- c(rows, "\\midrule")
}
tex <- c(
  "\\begin{tabular}{lrrrrrrrr}",
  "\\toprule",
  " & & & \\multicolumn{3}{c}{SEP $\\downarrow$} & \\multicolumn{3}{c}{SHD $\\downarrow$} \\\\",
  "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}",
  "Design & $d$ & $n$ & \\muGLIP{} & \\muFCI{} & Granger & \\muGLIP{} & \\muFCI{} & Granger \\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
writeLines(tex, args[3])
cat(tex, sep = "\n")
