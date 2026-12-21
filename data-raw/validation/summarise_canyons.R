# Summary of the canyon simulations: terrain (canyons, or the same valley
# network with relief cut to a fifth) by gene flow (along the best route only,
# or over every route), 20 landscapes per cell, analysed as scenario B. The
# predictions were fixed beforehand (corridoR_MEE/revision/predictions.md,
# "Predictions for the canyon simulations").
# Usage (from the package root): Rscript data-raw/validation/summarise_canyons.R <output folder>
out <- commandArgs(TRUE)[1]
f <- Sys.glob(file.path(out, "*", "rep*", "result_slope_patches1_1500m.csv"))
r <- do.call(rbind, lapply(f, read.csv))
r$cell <- paste(ifelse(r$relief >= 1, "canyons", "gentle"), r$routes, sep = "_")
write.csv(r, file.path(out, "results.csv"), row.names = FALSE)
one <- r[r$method == "corridoR" & r$response == "FST", ]
cat(nrow(one), "runs:\n"); print(table(one$cell))

cat("\nPrediction 1, the terrain (median over landscapes):\n")
print(aggregate(cbind(tortuosity, outside_05, distinct_10, distinct_05, n_pairs, minutes) ~ cell, one, median), digits = 3)

rr <- r[r$response %in% c("FST", "dM"), ]
cat("\nForecast accuracy, r with the true change (median over landscapes):\n")
print(reshape(aggregate(r ~ cell + response + method, rr, median), idvar = c("cell", "response"),
              timevar = "method", direction = "wide"), digits = 3, row.names = FALSE)
cat("\nCross-validated R2 (median over landscapes):\n")
print(reshape(aggregate(cv_r2 ~ cell + response + method, rr[!is.na(rr$cv_r2), ], median), idvar = c("cell", "response"),
              timevar = "method", direction = "wide"), digits = 3, row.names = FALSE)

key <- c("cell", "seed", "response")
w <- reshape(rr[, c(key, "method", "r")], idvar = key, timevar = "method", direction = "wide")
names(w) <- sub("^r\\.", "", names(w))
margin <- function(a, b) w[[a]] - w[[b]]
within <- function(a, b) do.call(rbind, lapply(split(w, list(w$cell, w$response)), function(x) {
  d <- x[[a]] - x[[b]]; d <- d[is.finite(d)]
  if (!length(d)) return(NULL)
  data.frame(a = a, b = b, cell = x$cell[1], response = x$response[1], n = length(d), wins = sum(d > 0),
             median_margin = median(d), p_sign = binom.test(sum(d > 0), length(d))$p.value)
}))
between <- function(a, b, cell1, cell2, resp = "FST") {
  d <- margin(a, b)
  x <- d[w$cell == cell1 & w$response == resp]; y <- d[w$cell == cell2 & w$response == resp]
  if (!length(x) || !length(y)) return(NULL)
  data.frame(a = a, b = b, response = resp, larger_in = cell1, than_in = cell2, median_1 = median(x), median_2 = median(y),
             p_one_sided = suppressWarnings(wilcox.test(x, y, alternative = "greater")$p.value))
}
cat("\nPrediction 2, routes against straight lines (forecast r, landscape by landscape):\n")
print(within("corridoR", "transect"), digits = 3, row.names = FALSE)
print(rbind(between("corridoR", "transect", "canyons_best", "gentle_best"),
            between("corridoR", "transect", "canyons_all", "gentle_all")), digits = 3, row.names = FALSE)
cat("\nPrediction 3, corridors against the path buffer:\n")
p3 <- do.call(rbind, lapply(c("corridor_fixed", "corridor_wide", "corridoR"), within, b = "buffer_only"))
print(p3[order(p3$response, p3$a, p3$cell), ], digits = 3, row.names = FALSE)
print(do.call(rbind, lapply(c("corridor_fixed", "corridor_wide", "corridoR"), between, b = "buffer_only",
                            cell1 = "canyons_all", cell2 = "canyons_best")), digits = 3, row.names = FALSE)
write.csv(rbind(within("corridoR", "transect"), p3, within("corridoR", "random_forest")), file.path(out, "wins.csv"), row.names = FALSE)

# Prediction 4: the moisture group alone, by width (the width-choice table of each landscape)
bw <- do.call(rbind, lapply(Sys.glob(file.path(out, "*", "rep*", "bandwidth_slope_patches1_1500m.csv")), function(p) {
  b <- read.csv(p); b <- b[b$group == "wetness", ]
  res <- read.csv(file.path(dirname(p), "result_slope_patches1_1500m.csv"))[1, ]
  data.frame(cell = paste(ifelse(res$relief >= 1, "canyons", "gentle"), res$routes, sep = "_"), seed = res$seed,
             buffer = b$Rsquared[b$bandwidth == "lcp_400m"], lcc_0.01 = b$Rsquared[b$bandwidth == "lcc_0.01"],
             lcc_0.05 = b$Rsquared[b$bandwidth == "lcc_0.05"])
}))
if (!is.null(bw)) {
  bw$gain <- pmax(bw$lcc_0.01, bw$lcc_0.05) - bw$buffer; bw$gain_wide <- bw$lcc_0.05 - bw$buffer
  cat("\nPrediction 4, the moisture group on its own (R2 of FST, median over landscapes):\n")
  print(aggregate(cbind(buffer, lcc_0.01, lcc_0.05, gain_wide) ~ cell, bw, median), digits = 3)
  for (other in setdiff(unique(bw$cell), "canyons_all")) {
    x <- bw$gain_wide[bw$cell == "canyons_all"]; y <- bw$gain_wide[bw$cell == other]
    if (length(x) && length(y)) cat(sprintf("  gain of the wide corridor over the buffer, canyons_all against %s: p = %.3g (one-sided)\n", other,
                                             suppressWarnings(wilcox.test(x, y, alternative = "greater")$p.value)))
  }
  write.csv(bw, file.path(out, "moisture_by_width.csv"), row.names = FALSE)
}
