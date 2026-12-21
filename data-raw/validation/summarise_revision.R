# Summarises the analyses added in revision (see run_revision.sh): how
# forecast accuracy changes as the driver of migration direction is measured
# less well at the sites, and what cross-validation by site does to the
# cross-validated fit and to the forecasts.
# Usage: Rscript data-raw/validation/summarise_revision.R <revision folder> [original folder]
args <- commandArgs(TRUE)
root <- args[1]; orig <- if (length(args) > 1) args[2] else NULL
methods <- c("corridoR", "buffer_only", "transect", "corridor_fixed", "random_forest")

read_all <- function(dir, pattern) {
  f <- list.files(dir, pattern, recursive = TRUE, full.names = TRUE)
  if (!length(f)) return(NULL)
  x <- do.call(rbind, lapply(f, function(p) {
    d <- read.csv(p)
    d$scenario_set <- if (grepl("valleys_warmer", p)) "C" else if (grepl("_true", basename(p))) "A" else "B"
    d
  }))
  x[x$response %in% c("FST", "dM"), ]
}

# ---- how well the direction driver is measured --------------------------------
x <- read_all(root, "^result_slope_patches1_1500m(_rel[0-9.]+|_drop-[a-z-]+)\\.csv$")
base <- read_all(orig, "^result_slope_patches1_1500m\\.csv$")   # scenario B as published: measured exactly
if (!is.null(base)) { base$cv_block <- "pair"; base$site_rel <- 1; base$site_drop <- ""
  x <- rbind(x, base[, names(x)]) }
x <- x[x$scenario_set == "B" & x$cv_block == "pair", ]
x$site_drop[is.na(x$site_drop)] <- ""                     # read.csv reads the empty field as NA
x$setting <- ifelse(nzchar(x$site_drop), paste("omit", gsub(",", " and ", x$site_drop)),
                    ifelse(x$site_rel < 1, sprintf("reliability %.2f", x$site_rel), "exact"))
ord <- c("exact", "reliability 0.75", "reliability 0.50", "reliability 0.25",
         "omit moisture and runoff", "omit moisture and runoff and snowpack")
x$setting <- factor(x$setting, levels = intersect(ord, unique(x$setting)))
# Median accuracy per group, and a paired test of corridoR against each
# alternative on the landscapes both ran (matched by seed).
sum_by <- function(d, by) {
  strata <- setdiff(by, "method")
  out <- do.call(rbind, lapply(split(d, d[by], drop = TRUE), function(g) {
    key <- do.call(paste, c(g[1, strata, drop = FALSE], sep = "\r"))
    all_key <- do.call(paste, c(d[strata], sep = "\r"))
    ref <- d[all_key == key & d$method == "corridoR", ]
    m <- match(g$seed, ref$seed)
    v <- g$r[!is.na(m)]; rv <- ref$r[m[!is.na(m)]]
    paired <- g$method[1] != "corridoR" && length(v) > 1
    data.frame(g[1, by, drop = FALSE], n = nrow(g), median = median(g$r),
               q10 = quantile(g$r, 0.1), q90 = quantile(g$r, 0.9),
               sign_top25 = median(g$sign_top25), cv_r2 = median(g$cv_r2),
               corridoR_better = if (paired) sum(rv > v) else NA,
               p = if (paired) suppressWarnings(wilcox.test(rv, v, paired = TRUE, exact = FALSE)$p.value) else NA,
               row.names = NULL)
  }))
  out <- out[do.call(order, c(lapply(strata, function(k) out[[k]]), list(-out$median))), ]
  rownames(out) <- NULL
  out
}
deg <- sum_by(x, c("setting", "response", "method"))
write.csv(deg, file.path(root, "summary_driver.csv"), row.names = FALSE)
cat("\n== Forecast accuracy as the direction driver is measured less well (scenario B) ==\n")
print(deg[deg$response == "dM", ], row.names = FALSE, digits = 3)
cat("\n(FST, which does not use the site contrasts, for comparison)\n")
print(deg[deg$response == "FST" & deg$method %in% c("corridoR", "random_forest"), ], row.names = FALSE, digits = 3)

# ---- cross-validation by site ----------------------------------------------------
s <- read_all(root, "^result_.*_siteCV\\.csv$")
if (!is.null(s)) {
  s$block <- "site"
  o <- if (!is.null(orig)) read_all(orig, "^result_(true|slope_patches1_1500m)\\.csv$") else NULL
  if (!is.null(o)) o$block <- "pair"
  b <- rbind(s[, c("scenario_set", "seed", "response", "method", "r", "sign_top25", "cv_r2", "block")],
             if (!is.null(o)) o[, c("scenario_set", "seed", "response", "method", "r", "sign_top25", "cv_r2", "block")])
  cv <- sum_by(b, c("block", "scenario_set", "response", "method"))
  write.csv(cv, file.path(root, "summary_siteCV.csv"), row.names = FALSE)
  cat("\n== Cross-validation by pair and by site ==\n")
  print(cv[cv$method %in% c("corridoR", "random_forest"), ], row.names = FALSE, digits = 3)
  # the cross-validated fit itself, which is what the optimism shows up in
  w <- b[b$method == "corridoR" & !is.na(b$cv_r2), ]
  fit <- aggregate(cv_r2 ~ block + scenario_set + response, w, median)
  cat("\nCross-validated R2 of the fitted model (corridoR):\n")
  print(reshape(fit, idvar = c("scenario_set", "response"), timevar = "block", direction = "wide"),
        row.names = FALSE, digits = 3)
}
