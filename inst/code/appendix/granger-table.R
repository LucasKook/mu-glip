### TeX table of the full-conditioning Granger baseline (appendix "A
### full-conditioning Granger baseline"): random designs (VAR(1) panel fully
### observed and with bidirected-edge probability 0.1 and 0.3) and district
### designs (granger-district.R), with the SEP of the Granger graph from oracle
### decisions (column "Granger Oracle") in every row. Inputs: summary.csv of
### dmg-granger-baseline.R for the panels with bidirected .1 and .3,
### summary.csv of granger-log.R (mu-GLIP with log weights), population.csv of
### granger-population.R for bidirected .1 and .3, and summary.csv of
### granger-district.R. Without latent processes the Granger graph from oracle
### decisions is the true graph, so its SEP is 0 for the fully observed rows.
### Usage (package root):
###   Rscript inst/code/appendix/granger-table.R <summary_bid0p1.csv> <summary_bid0p3.csv> \
###     <summary_log.csv> <population_bid0p1.csv> <population_bid0p3.csv> \
###     <summary_district.csv> <out.tex>

args <- commandArgs(trailingOnly = TRUE)
x <- read.csv(args[1], stringsAsFactors = FALSE)
x <- x[x$design == "fully observed" | x$design == "partially observed", ]
x$bid <- ifelse(x$design == "fully observed", 0, .1)
y <- read.csv(args[2], stringsAsFactors = FALSE)
y$bid <- .3
x <- rbind(x[, intersect(names(x), names(y))], y[, intersect(names(x), names(y))])
x$design <- c("0" = "fully", "0.1" = "partially, 0.1", "0.3" = "partially, 0.3")[as.character(x$bid)]
lw <- read.csv(args[3], stringsAsFactors = FALSE)
x <- merge(x, lw[, c("design", "d", "n", "sep_log", "shd_log")], by = c("design", "d", "n"))
stopifnot(nrow(x) == 27L)
fl <- rbind(cbind(bid = .1, aggregate(sep ~ d, read.csv(args[4]), mean)),
            cbind(bid = .3, aggregate(sep ~ d, read.csv(args[5]), mean)),
            data.frame(bid = 0, d = 3:5, sep = 0))
x$sep_floor <- fl$sep[match(paste(x$bid, x$d), paste(fl$bid, fl$d))]
x$label <- paste0("random, ", c("0" = "fully", "0.1" = "0.1", "0.3" = "0.3")[as.character(x$bid)])
x$order <- match(x$bid, c(0, .1, .3))
z <- read.csv(args[6], stringsAsFactors = FALSE)
z$label <- ifelse(z$s == 3, "district, $s=3$", "district, $s=d$")
z$order <- ifelse(z$s == 3, 4, 5)
cols <- c("label", "order", "d", "n", "sep_glip", "sep_log", "sep_fci", "sep_granger",
          "sep_floor", "shd_glip", "shd_log", "shd_fci", "shd_granger")
a <- rbind(x[, cols], z[, cols])
a <- a[order(a$order, a$d, a$n), ]
stopifnot(nrow(a) == 47L, !anyNA(a))

fmt <- function(v, digits) {
  s <- formatC(v, format = "f", digits = digits)
  r <- round(v, digits)
  best <- r == min(r)
  if (!all(best)) s[best] <- paste0("\\textbf{", s[best], "}")
  s
}
rows <- character()
for (g in unique(a$order)) {
  b <- a[a$order == g, ]
  for (k in seq_len(nrow(b))) {
    sep <- fmt(unlist(b[k, c("sep_glip", "sep_log", "sep_fci", "sep_granger")]), 3)
    shd <- fmt(unlist(b[k, c("shd_glip", "shd_log", "shd_fci", "shd_granger")]), 2)
    lab <- if (k == 1) sprintf("\\multirow{%d}{*}{%s}", nrow(b), b$label[1]) else ""
    rows <- c(rows, paste0(paste(c(lab, b$d[k], format(b$n[k], big.mark = ","), sep,
      formatC(b$sep_floor[k], format = "f", digits = 3), shd), collapse = " & "), " \\\\"))
  }
  if (g != max(a$order)) rows <- c(rows, "\\midrule")
}
tex <- c(
  "\\begin{tabular}{lrrrrrrrrrrr}",
  "\\toprule",
  " & & & \\multicolumn{5}{c}{SEP $\\downarrow$} & \\multicolumn{4}{c}{SHD $\\downarrow$} \\\\",
  "\\cmidrule(lr){4-8}\\cmidrule(lr){9-12}",
  "Design & $d$ & $n$ & \\muGLIP{} & log & \\muFCI{} & Granger & Granger Oracle & \\muGLIP{} & log & \\muFCI{} & Granger \\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
writeLines(tex, args[7])
