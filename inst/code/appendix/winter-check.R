### Read-only checks behind the drift appendix (C.7): weather and pollution in
### January 2014-2017, heating seasons, and the edges that change when the
### two-year windows start to contain January 2016. No fitting.
### Usage (repository root, after reproduce/e3.sh):
###   Rscript inst/code/appendix/winter-check.R <audit_dir> <subsets_root> \
###     <fullseries_compare_dir> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: winter-check.R <audit_dir> <subsets_root> <compare_dir> <out_dir>")
aud <- args[1]; subsets_root <- args[2]; compare_dir <- args[3]; out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(file.path(aud, "daily.csv"), check.names = FALSE); d$date <- as.Date(d$date)
cn <- read.csv(file.path(aud, "counts.csv"), check.names = FALSE); cn$date <- as.Date(cn$date)
vars <- setdiff(names(d), "date")
logv <- c("PM2.5","PM10","SO2","NO2","CO","O3")
ym <- format(d$date, "%Y-%m")
# heating season: 15 Nov - 15 Mar in Beijing
hs <- function(x) { y <- as.integer(format(x,"%Y")); m <- as.integer(format(x,"%m")); dd <- as.integer(format(x,"%d"))
  s <- ifelse(m >= 11, y, y - 1L); on <- (m == 11 & dd >= 15) | m == 12 | m <= 2 | (m == 3 & dd <= 15)
  ifelse(on, paste0(s, "/", substr(s + 1, 3, 4)), NA) }
d$season <- hs(d$date)

cat("== 1. January months: mean (log scale for pollutants), SD, missing days, days < 24 h\n")
jan <- ym %in% c("2014-01","2015-01","2016-01","2017-01")
out <- do.call(rbind, lapply(vars, function(v) {
  x <- d[[v]]; if (v %in% logv) x <- log(x)
  do.call(rbind, lapply(c("2014-01","2015-01","2016-01","2017-01"), function(m) {
    i <- ym == m
    data.frame(var = v, month = m, mean = mean(x[i], na.rm = TRUE), sd = sd(x[i], na.rm = TRUE),
               na_days = sum(is.na(x[i])), short_days = sum(cn[[v]][i] < 24))
  }))}))
print(reshape(out[, c("var","month","mean")], idvar = "var", timevar = "month", direction = "wide"), digits = 3, row.names = FALSE)
print(reshape(out[, c("var","month","sd")], idvar = "var", timevar = "month", direction = "wide"), digits = 3, row.names = FALSE)
raw <- sapply(c("2014-01","2015-01","2016-01","2017-01"), function(m) colMeans(d[ym == m, vars], na.rm = TRUE))
cat("raw means (original units):\n"); print(round(raw, 2))
cat("missing / short days per month (only nonzero):\n"); print(subset(out, na_days > 0 | short_days > 0)[, c("var","month","na_days","short_days")], row.names = FALSE)
write.csv(out, file.path(out_dir, "january.csv"), row.names = FALSE)

cat("\n== 2. Heating seasons (15 Nov-15 Mar): medians of raw values and ratios (coal tracer SO2, SO2/NO2, CO/PM2.5)\n")
h <- d[!is.na(d$season), ]
hsum <- do.call(rbind, lapply(split(h, h$season), function(z) data.frame(
  season = z$season[1], days = nrow(z),
  PM2.5 = median(z$PM2.5, na.rm=TRUE), SO2 = median(z$SO2, na.rm=TRUE), NO2 = median(z$NO2, na.rm=TRUE),
  CO = median(z$CO, na.rm=TRUE), TEMP = mean(z$TEMP, na.rm=TRUE), DEWP = mean(z$DEWP, na.rm=TRUE),
  WSPM = mean(z$WSPM, na.rm=TRUE),
  SO2_NO2 = median(z$SO2 / z$NO2, na.rm=TRUE), CO_PM25 = median(z$CO / z$PM2.5, na.rm=TRUE),
  cor_logCO_logPM = cor(log(z$CO), log(z$PM2.5), use = "complete"),
  cor_logSO2_logPM = cor(log(z$SO2), log(z$PM2.5), use = "complete"),
  cor_logPM_DEWP = cor(log(z$PM2.5), z$DEWP, use = "complete"),
  cor_logPM_WSPM = cor(log(z$PM2.5), z$WSPM, use = "complete"))))
print(hsum, digits = 3, row.names = FALSE); write.csv(hsum, file.path(out_dir, "heating-seasons.csv"), row.names = FALSE)

cat("\n== 3. Same for non-heating months (16 Mar-14 Nov) per year, as a control\n")
nh <- d[is.na(d$season), ]; nh$yr <- format(nh$date, "%Y")
print(do.call(rbind, lapply(split(nh, nh$yr), function(z) data.frame(year = z$yr[1], days = nrow(z),
  SO2 = median(z$SO2, na.rm=TRUE), NO2 = median(z$NO2, na.rm=TRUE), PM2.5 = median(z$PM2.5, na.rm=TRUE),
  SO2_NO2 = median(z$SO2/z$NO2, na.rm=TRUE)))), digits = 3, row.names = FALSE)

cat("\n== 4. Step attribution: two-year windows ending Dec 2015 -> Jan 2016 -> Feb 2016\n")
per <- read.csv(file.path(compare_dir, "per-window.csv"))
ws <- c(dec = "years2_20140101_20151231", jan = "years2_20140201_20160131", feb = "years2_20140301_20160229")
sub <- read.csv(file.path(subsets_root, "subsets.csv"), stringsAsFactors = FALSE)
p <- per[per$window_id %in% ws & per$available, c("subset_id","window_id","method","sep","graph_distance")]
w <- reshape(p[, c("subset_id","method","window_id","sep")], idvar = c("subset_id","method"), timevar = "window_id", direction = "wide")
names(w) <- sub("sep.", "", names(w)); names(w)[match(ws, names(w))] <- names(ws)
w$step <- w$jan - w$dec; w$step2 <- w$feb - w$dec
for (m in c("GLIP","PC")) {
  z <- w[w$method == m, ]
  cat(sprintf("%s: mean SEP %.3f -> %.3f -> %.3f; Dec->Jan up in %d, equal %d, down %d of %d subsets\n", m,
    mean(z$dec), mean(z$jan), mean(z$feb), sum(z$step > 0), sum(z$step == 0), sum(z$step < 0), nrow(z)))
  z <- merge(z, sub, by = "subset_id")
  att <- t(sapply(setdiff(vars, "SO2"), function(v) { has <- grepl(paste0("(^|,)", gsub(".", "\\.", v, fixed=TRUE), "(,|$)"), z$vars)
    c(with = mean(z$step[has]), without = mean(z$step[!has]), n_with = sum(has)) }))
  cat("  mean Dec->Jan SEP step for subsets with / without each variable:\n"); print(round(att, 3))
}
write.csv(w, file.path(out_dir, "step-per-subset.csv"), row.names = FALSE)

cat("\n== 5. Edges changing at the step (all subsets, primary profile; counts of subsets)\n")
ed <- do.call(rbind, lapply(sub$subset_id, function(s) {
  e <- read.csv(file.path(subsets_root, s, "analysis-selected/edge_presence.csv"), stringsAsFactors = FALSE)
  e <- e[e$profile == "primary" & e$window_id %in% ws & e$available, ]
  if (!nrow(e)) return(NULL); e$subset_id <- s; e }))
ed$edge <- with(ed, ifelse(type == "directed", paste(from, "->", to), paste(from, "<->", to)))
ew <- reshape(ed[, c("subset_id","method","edge","window_id","present")], idvar = c("subset_id","method","edge"),
              timevar = "window_id", direction = "wide")
names(ew) <- sub("present.", "", names(ew)); names(ew)[match(ws, names(ew))] <- names(ws)
for (m in c("GLIP","PC")) {
  z <- ew[ew$method == m, ]
  ch <- aggregate(cbind(added_jan = z$jan > z$dec, removed_jan = z$jan < z$dec,
                        added_feb = z$feb > z$dec, removed_feb = z$feb < z$dec) ~ edge, z, sum)
  ch$net_feb <- ch$added_feb - ch$removed_feb
  ch <- ch[rowSums(ch[, 2:5]) > 0, ]; ch <- ch[order(-(ch$added_feb + ch$removed_feb)), ]
  cat(m, ": edges in Dec / Jan / Feb windows (sum over subsets):", sum(z$dec), sum(z$jan), sum(z$feb), "\n")
  print(head(ch, 15), row.names = FALSE)
  write.csv(ch, file.path(out_dir, paste0("edge-changes-", m, ".csv")), row.names = FALSE)
}
