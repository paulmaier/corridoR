# Summary of the terrain simulations (run_terrain.sh): forecast accuracy and
# cross-validated fit of each method in each terrain and reach of gene flow,
# corridoR's margins over the alternatives, and the route measures of each
# terrain (how much paths bend, how much of the ground within 5% of the least
# cost lies outside the path buffer, and the share of pairs with distinct routes).
# Usage (from the package root): Rscript data-raw/validation/summarise_terrain.R <output folder>
out <- commandArgs(TRUE)[1]
f <- Sys.glob(file.path(out, "*", "rep*", "result_slope_patches1_1500m.csv"))
r <- do.call(rbind, lapply(f, read.csv))
r$cell <- paste0(r$terrain, "_", r$pair_km, "km")
write.csv(r, file.path(out, "results.csv"), row.names = FALSE)
cat(length(unique(paste(r$cell, r$seed))), "runs\n")
print(table(r$cell[r$method == "corridoR" & r$response == "FST"]))

cat("\nRoute measures (median over runs):\n")
rt <- r[r$method == "corridoR" & r$response == "FST", ]
print(aggregate(cbind(tortuosity, outside_05, outside_10, detour, distinct_10, distinct_05, n_pairs) ~ cell, rt, median), digits = 3)

cat("\nForecast accuracy, r with the true change (median over runs):\n")
fa <- aggregate(r ~ cell + response + method, r[r$response %in% c("FST", "dM"), ], median)
print(reshape(fa, idvar = c("cell", "response"), timevar = "method", direction = "wide"), digits = 3, row.names = FALSE)

cat("\nCross-validated R2 (median over runs):\n")
cv <- aggregate(cv_r2 ~ cell + response + method, r[r$response %in% c("FST", "dM") & !is.na(r$cv_r2), ], median)
print(reshape(cv, idvar = c("cell", "response"), timevar = "method", direction = "wide"), digits = 3, row.names = FALSE)

# corridoR (and the fixed corridor) against each alternative, run by run
cat("\nWins out of runs, forecast r (sign test p):\n")
key <- c("cell", "seed", "response")
w <- reshape(r[r$response %in% c("FST", "dM"), c(key, "method", "r")], idvar = key, timevar = "method", direction = "wide")
names(w) <- sub("^r\\.", "", names(w))
pairs <- list(c("corridoR", "buffer_only"), c("corridoR", "transect"), c("corridoR", "corridor_fixed"),
              c("corridor_fixed", "buffer_only"), c("corridor_wide", "buffer_only"), c("corridoR", "random_forest"))
wins <- do.call(rbind, lapply(pairs, function(p) do.call(rbind, lapply(split(w, list(w$cell, w$response)), function(x) {
  d <- x[[p[1]]] - x[[p[2]]]; d <- d[is.finite(d)]
  if (!length(d)) return(NULL)
  data.frame(a = p[1], b = p[2], cell = x$cell[1], response = x$response[1], n = length(d), wins = sum(d > 0),
             median_diff = median(d), p = binom.test(sum(d > 0), length(d))$p.value)
}))))
print(wins[order(wins$a, wins$b, wins$response, wins$cell), ], digits = 3, row.names = FALSE)
write.csv(wins, file.path(out, "wins.csv"), row.names = FALSE)

# Across all runs: does the margin follow the route measures?
cat("\nSpearman correlation across runs between margin and route measure:\n")
mm <- merge(w, rt[, c("cell", "seed", "tortuosity", "outside_05", "distinct_10")], by = c("cell", "seed"))
for (p in list(c("corridoR", "transect", "tortuosity"), c("corridor_fixed", "buffer_only", "outside_05"),
               c("corridoR", "buffer_only", "outside_05"), c("corridor_fixed", "buffer_only", "distinct_10"),
               c("corridoR", "buffer_only", "distinct_10"))) for (rn in c("FST", "dM")) {
  x <- mm[mm$response == rn, ]
  ct <- suppressWarnings(cor.test(x[[p[3]]], x[[p[1]]] - x[[p[2]]], method = "spearman"))
  cat(sprintf("  %s - %s vs %s, %s: rho %.2f (p %.3g, n %d)\n", p[1], p[2], p[3], rn, ct$estimate, ct$p.value, nrow(x)))
}
