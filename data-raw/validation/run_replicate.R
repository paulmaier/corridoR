# One validation replicate: simulate a landscape, run the corridoR workflow,
# and compare forecasts of change in FST and dM with the change built into the
# simulation. Four alternatives are fit for comparison: Cubist with every
# feature group in a 400 m path buffer, Cubist with straight-line transects,
# Cubist with every group in the same least cost corridor (q = 0.01), and a
# random forest on the corridoR features.
#
# Usage (from the package root):
#   Rscript data-raw/validation/run_replicate.R <seed> <outdir> <scenario>
# with scenario "valleys" or "valleys_warmer" (see data-raw/make_example.R).
#
# Settings (environment variables):
#   REUSE=1        analyse a landscape already simulated in <outdir>
#   RESIST         surface the analysis uses: "true" (the one that generated
#                  gene flow, default) or "slope" (its slope component only,
#                  which misses that toads also track moisture)
#   PATCHES        patchy variation added to the moisture layer on the land
#                  between meadows, in units of the layer's standard deviation
#                  (default 0)
#   PATCH_SIZE     size of those patches in metres (default 1500)
#   CV_BLOCK       "pair" (default) or "site": cross-validation folds for
#                  bandwidth selection and model tuning hold out pairs, or
#                  whole sites with every pair that involves them
#   SITE_REL       how well the water layers (moisture, snowpack, runoff) are
#                  measured at the meadows, as a reliability: the squared
#                  correlation between measured and true values, both for
#                  today's value and for its projected change (default 1,
#                  exact). Each meadow gets one error for its level and one
#                  for its change, shared by the three layers, so averaging
#                  the layers cannot remove it.
#   SITE_DROP      comma-separated layers left out of the meadow contrasts,
#                  for example "moisture,runoff" (default none)
#   PAIR_KM        pairs of meadows closer than this are analysed (default 15)
#   BUFFER_M       half-width of the path buffer and of the straight transect
#                  (default 400; 300 on the 100 m grid of the canyons terrain,
#                  as in the toad's analysis)
#   SIM_TERRAIN, SIM_KERNEL, SIM_RELIEF, SIM_ROUTES, SIM_RES  passed on to
#                  make_example.R (terrain, reach of gene flow, relief, which
#                  routes carry gene flow, and cell size; see there)
# Each result also records, as medians over the pairs, how much the least cost
# paths bend, how much of the ground within 5% and 10% of the least cost lies
# outside the path buffer, and the extra cost of the cheapest route that leaves
# the buffer in the middle half of the way, and the share of pairs with
# distinct routes: two or more runs of cells within 10% (5%) of the least cost
# across the middle of the pair, more than two buffer widths apart (as in the
# empirical datasets, corridoR_MEE/empirical/scripts/18_repcv_prep.R and
# 21_distinct_routes.R).
args <- commandArgs(TRUE)
seed <- as.integer(args[1]); dir <- args[2]; scen <- args[3]
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(SIM_SEED = seed, SIM_OUT = dir, SIM_SCENARIO = scen)
resist <- Sys.getenv("RESIST", "true")
patches <- as.numeric(Sys.getenv("PATCHES", "0"))
patch_size <- as.numeric(Sys.getenv("PATCH_SIZE", "1500"))
cv_block <- Sys.getenv("CV_BLOCK", "pair")
site_rel <- as.numeric(Sys.getenv("SITE_REL", "1"))
site_drop <- strsplit(Sys.getenv("SITE_DROP", ""), ",")[[1]]
pair_km <- as.numeric(Sys.getenv("PAIR_KM", "15"))
buffer_m <- as.numeric(Sys.getenv("BUFFER_M", "400"))
tag <- paste0("_", resist, if (patches > 0) sprintf("_patches%g_%gm", patches, patch_size) else "",
              if (cv_block == "site") "_siteCV" else "",
              if (site_rel < 1) sprintf("_rel%g", site_rel) else "",
              if (length(site_drop)) paste0("_drop-", paste(site_drop, collapse = "-")) else "")
if (Sys.getenv("REUSE") == "1" && file.exists(file.path(dir, "simulation_truth.rds"))) {
  devtools::load_all(quiet = TRUE)
} else {
  source("data-raw/make_example.R")
}
suppressPackageStartupMessages({ library(terra); library(sf) })
t0 <- proc.time()

f <- function(x) file.path(dir, x)
land <- rast(f("landscape.tif"))
dem <- land[["elevation"]]
resistance <- land[[c(true = "resistance", slope = "resistance_slope")[[resist]]]]
env <- rast(f("env_present.tif")); env_future <- rast(f("env_future.tif"))
# Patches stand for rock, water and canopy in a satellite moisture index: the
# same today and in future, and absent from the true moisture that shapes gene
# flow. Meadows themselves are measured from their own, consistently wet
# polygons, so the patches affect only the route measurements.
env_site <- env; env_future_site <- env_future
if (patches > 0) {
  set.seed(seed + 9999)
  nz <- env$moisture; values(nz) <- rnorm(ncell(nz))
  nz <- focal(nz, focalMat(nz, patch_size, "Gauss"), fun = "sum", na.policy = "omit", fillvalue = 0)
  nz <- nz / global(nz, "sd", na.rm = TRUE)[[1]] * patches * global(env$moisture, "sd", na.rm = TRUE)[[1]]
  env$moisture <- env$moisture + nz; env_future$moisture <- env_future$moisture + nz
}
sites <- st_read(f("sites.gpkg"), quiet = TRUE)
# Values at the meadows, today and in future. Water layers can be measured
# with error (SITE_REL) and any layer can be left out (SITE_DROP).
site_vals <- function(e) data.frame(site = sites$site, terra::extract(e, terra::vect(sites), ID = FALSE))
sv_now <- site_vals(env_site); sv_fut <- site_vals(env_future_site)
if (site_rel < 1) {
  set.seed(seed + 7777)
  z <- rnorm(nrow(sites)); u <- rnorm(nrow(sites))
  k <- sqrt((1 - site_rel) / site_rel)
  for (v in c("moisture", "snowpack", "runoff")) {
    s0 <- sd(sv_now[[v]]); sd_change <- sd(sv_fut[[v]] - sv_now[[v]])
    sv_fut[[v]] <- sv_fut[[v]] + k * s0 * z + k * sd_change * u
    sv_now[[v]] <- sv_now[[v]] + k * s0 * z
  }
}
sv_now <- sv_now[setdiff(names(sv_now), site_drop)]; sv_fut <- sv_fut[setdiff(names(sv_fut), site_drop)]
tmrca <- read.csv(f("lineage_tmrca.csv"))
truth <- readRDS(f("simulation_truth.rds"))

# Step 1: genetics
pc <- read_genotypes(f("example.str"))
fst <- pairwise_fst(pc); gen <- pairwise_table(fst, directional_gst(pc)$dM)

# Steps 2-3: paths, corridors, extraction
tr <- make_transition(resistance, barrier = 1e6)
acc <- accumulated_cost(tr, sites)
xy <- st_coordinates(sites); rownames(xy) <- sites$site
pairs <- as.data.frame(t(combn(sites$site, 2))); names(pairs) <- c("from", "to")
pairs <- pairs[sqrt(rowSums((xy[pairs$from, ] - xy[pairs$to, ])^2)) < pair_km * 1000, ]
paths <- least_cost_paths(tr, sites, pairs = pairs, dem = dem)
both <- c(env, env_future); names(both) <- c(names(env), paste0(names(env), "_f"))
# straight-line transects between meadows, the usual alternative to paths
seg <- st_sfc(lapply(seq_len(nrow(pairs)), function(k)
  st_linestring(rbind(xy[pairs$from[k], ], xy[pairs$to[k], ]))), crs = st_crs(sites))
transects <- st_sf(from = pairs$from, to = pairs$to, geometry = st_buffer(seg, buffer_m))
transect <- corridor_extract(both, pairs, buffers = transects, progress = FALSE)
bands <- list(
  lcp_400m = corridor_extract(both, pairs, buffers = path_buffers(paths, buffer_m)[[1]], progress = FALSE),  # named for its default width
  lcc_0.01 = corridor_extract(both, pairs, acc = acc, q = 0.01, progress = FALSE),
  lcc_0.05 = corridor_extract(both, pairs, acc = acc, q = 0.05, progress = FALSE))

# How the routes run: bending of the least cost paths, the share of near-equal
# routes outside the path buffer, and the cost of leaving the buffer midway
plan_len <- as.numeric(st_length(st_simplify(st_geometry(paths), dTolerance = res(resistance)[1])))
tmpl <- rast(acc[[1]]); cxy <- xyFromCell(tmpl, seq_len(ncell(tmpl)))
bufs <- path_buffers(paths, buffer_m)[[1]]
route_lanes <- function(s, tmpl, a, b, w, tol = c(0.05, 0.10)) {
  cstar <- min(s, na.rm = TRUE)
  D <- sqrt(sum((b - a)^2)); m <- (a + b) / 2
  u <- c(-(b - a)[2], (b - a)[1]) / D                       # unit vector across the pair
  step <- res(tmpl)[1]
  tt <- seq(-D, D, by = step)
  cl <- cellFromXY(tmpl, cbind(m[1] + tt * u[1], m[2] + tt * u[2]))
  sv <- rep(NA_real_, length(cl)); sv[!is.na(cl)] <- s[cl[!is.na(cl)]]
  vapply(tol, function(tl) {
    near <- !is.na(sv) & sv <= (1 + tl) * cstar
    if (!any(near)) return(0)
    r <- rle(near); end <- cumsum(r$lengths); start <- end - r$lengths + 1
    on <- which(r$values)
    gaps <- (start[on][-1] - end[on][-length(on)] - 1) * step
    1 + sum(gaps >= 2 * w)
  }, numeric(1))
}
route <- t(vapply(seq_len(nrow(pairs)), function(k) {
  s <- values(acc[[pairs$from[k]]], mat = FALSE) + values(acc[[pairs$to[k]]], mat = FALSE)
  cstar <- min(s, na.rm = TRUE)
  outside <- rep(TRUE, length(s)); outside[cells(tmpl, vect(bufs[k, ]))[, "cell"]] <- FALSE
  a <- xy[pairs$from[k], ]; b <- xy[pairs$to[k], ]; D <- sqrt(sum((a - b)^2))
  da <- sqrt((cxy[, 1] - a[1])^2 + (cxy[, 2] - a[2])^2); db <- sqrt((cxy[, 1] - b[1])^2 + (cxy[, 2] - b[2])^2)
  mid <- which(outside & da > 0.25 * D & db > 0.25 * D & is.finite(s))
  ln <- route_lanes(s, tmpl, a, b, buffer_m)
  c(outside_05 = mean(outside[which(s <= 1.05 * cstar)]), outside_10 = mean(outside[which(s <= 1.10 * cstar)]),
    detour = if (length(mid)) min(s[mid]) / cstar - 1 else NA_real_, routes_05 = ln[1], routes_10 = ln[2])
}, numeric(5)))
routes <- data.frame(pairs, tortuosity = plan_len / paths$euclidean - 1, route)

# Step 4: bandwidth per group
groups <- list(climate = c("snowpack", "runoff", "summer_temp"), wetness = "moisture",
               terrain = "slope", cover = "forest")
sel <- select_bandwidth(bands, fst[cbind(pairs$from, pairs$to)], groups, num.trees = 300, block = cv_block)
best <- attr(sel, "best")
write.csv(sel, f(paste0("bandwidth", tag, ".csv")), row.names = FALSE)

build <- function(bw_of, straight = FALSE) {
  pick <- function(suffix = "") {
    out <- pairs
    src <- if (straight) list(t = transect) else bands
    for (g in names(groups)) out[groups[[g]]] <- src[[if (straight) "t" else bw_of[[g]]]][paste0(groups[[g]], suffix)]
    out$path_length <- if (straight) sqrt(rowSums((xy[pairs$from, ] - xy[pairs$to, ])^2)) else paths$length
    both_directions(out)
  }
  now <- pick(); fut <- pick("_f")
  now <- cbind(now, site_contrast(sites, now, attributes = sv_now)[, -(1:2)])
  fut <- cbind(fut, site_contrast(sites, now, attributes = sv_fut)[, -(1:2)])
  lin <- st_drop_geometry(sites)[, c("site", "lineage")]
  now$LineageCross <- fut$LineageCross <- lineage_cross(now$from, now$to, lin, tmrca)
  list(now = now, fut = fut)
}
d <- build(best)
d_buf <- build(setNames(rep("lcp_400m", length(groups)), names(groups)))
d_tr <- build(NULL, straight = TRUE)
d_lcc <- build(setNames(rep("lcc_0.01", length(groups)), names(groups)))   # corridors for every group
d_wide <- build(setNames(rep("lcc_0.05", length(groups)), names(groups)))  # wide corridors for every group
y <- gen$dM[match(paste(d$now$from, d$now$to), paste(gen$from, gen$to))]
mg <- c(groups, list(climate.at = intersect(paste0(groups$climate, ".at"), names(d$now))))
mg <- mg[lengths(mg) > 0]

# Step 5-6: models and forecasts, for dM (direction) and FST (amount of gene flow)
yf <- gen$fst[match(paste(d$now$from, d$now$to), paste(gen$from, gen$to))]
feat <- setdiff(names(d$now), c("from", "to"))
forecast <- function(resp) {
  fc <- function(dd) fit_connectivity(dd, resp, mg, committees = c(1, 10, 50), neighbors = c(0, 5), block = cv_block)
  m <- fc(d$now); m_buf <- fc(d_buf$now); m_tr <- fc(d_tr$now); m_lcc <- fc(d_lcc$now); m_wide <- fc(d_wide$now)
  rf <- ranger::ranger(x = d$now[, feat], y = resp, num.trees = 1000, seed = seed, num.threads = 2)
  list(change = data.frame(
         corridoR = predict(m, d$fut) - predict(m, d$now),
         buffer_only = predict(m_buf, d_buf$fut) - predict(m_buf, d_buf$now),
         transect = predict(m_tr, d_tr$fut) - predict(m_tr, d_tr$now),
         corridor_fixed = predict(m_lcc, d_lcc$fut) - predict(m_lcc, d_lcc$now),
         corridor_wide = predict(m_wide, d_wide$fut) - predict(m_wide, d_wide$now),
         random_forest = predict(rf, d$fut[, feat])$predictions - predict(rf, d$now[, feat])$predictions),
       cv = c(m$best$Rsquared, m_buf$best$Rsquared, m_tr$best$Rsquared, m_lcc$best$Rsquared,
              m_wide$best$Rsquared, NA))
}
fd <- forecast(y); ff <- forecast(yf)

# Truth: change in net migration (for dM) and in total gene flow (for FST;
# more gene flow means lower FST, so its sign is flipped)
a <- d$now$from; b <- d$now$to
m0 <- truth$migration_now; m1 <- truth$migration_future
# dM describes asymmetry, so its truth is the change in the share of a pair's
# flow going each way; FST describes the amount of flow (as in Maier et al. 2022,
# which models magnitude and asymmetry separately). The change in absolute net
# flow, which mixes the two, is also reported.
share <- function(m) (m[cbind(b, a)] - m[cbind(a, b)]) / (m[cbind(b, a)] + m[cbind(a, b)])
true_dm <- share(m1) - share(m0)
true_dm_abs <- (m1[cbind(b, a)] - m1[cbind(a, b)]) - (m0[cbind(b, a)] - m0[cbind(a, b)])
true_fst <- -((m1[cbind(b, a)] + m1[cbind(a, b)]) - (m0[cbind(b, a)] + m0[cbind(a, b)]))
score <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth); pred <- pred[ok]; truth <- truth[ok]
  big <- abs(truth) >= quantile(abs(truth), 0.75)
  c(r = cor(pred, truth), sign_top25 = mean(sign(pred[big]) == sign(truth[big])))
}
methods <- c("corridoR", "buffer_only", "transect", "corridor_fixed", "corridor_wide", "random_forest")
res <- rbind(
  data.frame(response = "dM", method = methods,
             t(sapply(methods, function(k) score(fd$change[[k]], true_dm))), cv_r2 = fd$cv),
  data.frame(response = "dM_absolute", method = methods,
             t(sapply(methods, function(k) score(fd$change[[k]], true_dm_abs))), cv_r2 = fd$cv),
  data.frame(response = "FST", method = methods,
             t(sapply(methods, function(k) score(ff$change[[k]], true_fst))), cv_r2 = ff$cv))
res <- cbind(scenario = scen, seed = seed, outside_range = truth$outside_range,
             best_climate_bw = best[["climate"]], best_wetness_bw = best[["wetness"]],
             best_terrain_bw = best[["terrain"]], best_cover_bw = best[["cover"]], res,
             dM_vs_truth_net = cor(gen$dM, gen_net <- (m0[cbind(gen$to, gen$from)] - m0[cbind(gen$from, gen$to)])),
             minutes = (proc.time() - t0)[3] / 60, row.names = NULL)
res$resist <- resist; res$patches <- patches; res$patch_size <- patch_size
res$cv_block <- cv_block; res$site_rel <- site_rel; res$site_drop <- paste(site_drop, collapse = ",")
res$terrain <- Sys.getenv("SIM_TERRAIN", "valleys"); res$kernel <- as.numeric(Sys.getenv("SIM_KERNEL", "1"))
res$pair_km <- pair_km; res$n_pairs <- nrow(pairs)
res$relief <- as.numeric(Sys.getenv("SIM_RELIEF", "1")); res$routes <- Sys.getenv("SIM_ROUTES", "best")
res$buffer_m <- buffer_m; res$cell_m <- res(resistance)[1]
for (v in c("tortuosity", "outside_05", "outside_10", "detour")) res[[v]] <- median(routes[[v]], na.rm = TRUE)
res$distinct_10 <- mean(routes$routes_10 >= 2); res$distinct_05 <- mean(routes$routes_05 >= 2)
write.csv(res, f(paste0("result", tag, ".csv")), row.names = FALSE)
saveRDS(list(from = a, to = b, dM = fd$change, FST = ff$change, true_dm = true_dm, true_dm_abs = true_dm_abs, true_fst = true_fst, routes = routes), f(paste0("change", tag, ".rds")))
print(res)
