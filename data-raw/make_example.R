# Builds the simulated example shipped in inst/extdata.
#
# A 60 x 40 km range modeled loosely on the central Sierra Nevada: a long,
# gradual western slope rising from foothills to a crest near the eastern
# edge, a steep eastern escarpment in a rain shadow, and two west-flowing
# river canyons that deepen downstream. Eighty meadows sit between about 1000
# and 3400 m, a few of them on benches below the crest on the eastern side.
# Four lineages, arranged as in Yosemite: two at low elevation on either side
# of the southern canyon (West and South) and two at high elevation (North,
# above the northern canyon, and East along the crest). Lineages at the same
# elevation share their environment but not their history.
#
# Toads move most easily over gentle, forested ground. Migrants favor meadows
# that are wetter *relative to* the one they leave (the moisture index is on a
# log scale), so wetter, higher meadows receive more migrants than they send.
# Under warming (+4.2 C) the snow line climbs about 500 m. Low meadows lose the
# largest share of their moisture and the crest the smallest, so the pull
# toward higher meadows strengthens most in the foothills and fades toward the
# crest. Each lineage has its own moisture requirement: how strongly its
# migrants respond to a wetter destination differs between lineages.
#
# Run from the package root: Rscript data-raw/make_example.R
# The rasters are reproducible exactly. Genotypes depend on the linear algebra
# library R uses, so a rebuild matches the shipped files statistically, not
# bit for bit.

suppressPackageStartupMessages({ library(terra); library(sf) })
devtools::load_all(quiet = TRUE)
# SIM_SEED and SIM_OUT let the validation study build replicate landscapes
set.seed(as.integer(Sys.getenv("SIM_SEED", "2027")))
out <- Sys.getenv("SIM_OUT", "inst/extdata")
# SIM_SCENARIO (validation only):
#   "example" (default): the shipped example. Migrants respond to the moisture
#     contrast between meadows.
#   "valleys": winding valleys whose moist, gentle floors are the easy routes,
#     flanked by steep, dry ridges. Total gene flow between two meadows follows
#     the cost of the route between them; the direction of flow follows water
#     stress at the meadows, with no plateau beyond today's range.
#   "valleys_warmer": the same with a stronger warming, which pushes many
#     meadows outside today's range of moisture.
scenario <- Sys.getenv("SIM_SCENARIO", "example")
# SIM_TERRAIN (revision, with the valleys scenarios; unset leaves the terrain
# as it was):
#   "flat": relief cut to a tenth around the broad west-east profile, which
#     keeps the climate gradient but leaves routes little reason to bend
#   "passes1", "passes4": an impassable ridge between each of the two pairs of
#     closely spaced valleys, from the western edge to the crest, crossed by
#     one pass or by four
#   "sierra": the terrain of the terrain simulations in the paper, built from a field description
#     of the Yosemite toad's country and checked against the toad's resistance surface (see the
#     terrain section). Built for a 100 m grid (SIM_RES=100). SIM_RELIEF scales the relief.
#   "canyons": a first attempt at such terrain, kept for the record; too smooth, and its easy ground
#     was not organized along streams. Modelled on the Yosemite toad's (Maier et al. 2022). A
#     branching network of gentle valley floors, from which ridges rise more
#     steeply with distance to sharp crests broken by saddles, and a resistance
#     that rises tenfold for every 10 degrees of slope, as the toad's surface
#     does. Built for a 100 m grid (SIM_RES=100), the toad's. At that grid the
#     slope and resistance distributions and the route measures of the
#     validation study are close to the toad's (see the terrain section).
#     SIM_RELIEF scales the relief (default 1); 0.2 gives the same valley
#     network in gentle terrain.
# SIM_KERNEL (revision): multiplies the cost scale of gene flow (default 1);
#   2 lets migrants reach about twice as far.
# SIM_ROUTES (revision): which routes carry gene flow between two meadows.
#   "best" (default): the route of least cost alone, as before.
#   "all": every route, in proportion to how cheap it is. Each cell on the line
#     midway between the two meadows stands for the cheapest route through it,
#     and the pair's cost becomes a soft minimum over those routes: the least
#     cost less tol x least cost x log(sum over routes of
#     exp(-extra cost / (tol x least cost))). Routes within about tol of the
#     least cost count nearly in full, so a pair joined by a wide valley or by
#     several near-equal routes exchanges more migrants than its best route
#     alone implies. SIM_ROUTE_TOL sets tol (default 0.1).
sim_terrain <- Sys.getenv("SIM_TERRAIN", "")
kernel_scale <- as.numeric(Sys.getenv("SIM_KERNEL", "1"))
sim_routes <- Sys.getenv("SIM_ROUTES", "best")
route_tol <- as.numeric(Sys.getenv("SIM_ROUTE_TOL", "0.1"))
relief <- as.numeric(Sys.getenv("SIM_RELIEF", "1"))
# drawn for every terrain option, so the three share all later random draws
pass_u <- if (nzchar(sim_terrain)) runif(10) else NULL
crs_local <- "+proj=tmerc +lat_0=0 +lon_0=0 +k=1 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# ---- terrain ------------------------------------------------------------------
cell <- as.numeric(Sys.getenv("SIM_RES", "200"))
r <- rast(nrows = 40000 / cell, ncols = 60000 / cell, xmin = 0, xmax = 60000, ymin = 0, ymax = 40000, crs = crs_local)
xy <- xyFromCell(r, seq_len(ncell(r)))
x <- xy[, 1] / 60000; y <- xy[, 2] / 40000

logistic <- function(z) 1 / (1 + exp(-z))
smooth_noise <- function(w, sd = 1) {
  n <- setValues(r, rnorm(ncell(r)))
  n <- focal(n, w = focalMat(n, w, "Gauss"), fun = "sum", na.policy = "omit", fillvalue = 0)
  n / global(n, "sd", na.rm = TRUE)[[1]] * sd
}
crest <- 0.82 + 0.025 * sin(2 * pi * 1.4 * y + 1)            # the crest wanders a little
west <- x <= crest
base <- ifelse(west,
               1150 + 2450 * (x / crest)^1.7,                 # long gradual western slope
               3600 - 2000 * ((x - crest) / (1 - crest))^0.45) # steep eastern escarpment
spurs <- 220 * sin(2 * pi * (3.5 * y + 0.8 * x)) * pmin(1, x / crest)
canyon <- function(y0, depth, head = 0.72) {
  down <- pmin(1, pmax(0, (head - x) / head))^0.6              # deepens downstream (west)
  wid <- 0.008 + 0.012 * down                                   # narrow, steep-walled gorge
  yc <- y0 + 0.035 * sin(8 * x + y0 * 10)
  -depth * down * exp(-((y - yc)^2) / (2 * wid^2))
}
elev <- base + spurs + canyon(0.33, 1300) + canyon(0.70, 1150)
valleys <- grepl("^valleys", scenario)
warmer <- scenario == "valleys_warmer"
valley <- 0 * x
if (valleys) {
  # winding tributary valleys on the western slope: gentle floors, walls up to
  # about 30 degrees, tapering out below the crest
  for (k in seq_along(v0 <- c(0.12, 0.22, 0.50, 0.58, 0.86))) {
    yc <- v0[k] + 0.04 * sin(2 * pi * 2.6 * x + 1.7 * k)
    reach <- pmax(0, 1 - x / 0.78)^0.5
    shape <- exp(-((y - yc)^2) / (2 * 0.011^2))
    elev <- elev - 260 * reach * shape
    valley <- pmax(valley, reach * exp(-((y - yc)^2) / (2 * 0.016^2)))
  }
}
gentle_noise <- smooth_noise(1800, 110) + smooth_noise(600, 35)
dem <- setValues(r, elev) + gentle_noise
if (sim_terrain == "canyons") {
  # A branching drainage network: the routes of least cost from every cell to
  # the western edge over a random cost field merge as streams do. The cost is
  # lower along two trunk lines, so tributaries collect into two main valleys.
  trunk_y <- function(y0) y0 + 0.035 * sin(8 * x + y0 * 10)
  kf <- exp(values(smooth_noise(2500, 1.3))[, 1] + values(smooth_noise(500, 1.2))[, 1])
  near_trunk <- pmin(abs(y - trunk_y(0.33)), abs(y - trunk_y(0.70)))
  kf <- kf * (0.3 + 0.7 * (1 - exp(-(near_trunk / 0.012)^2)))
  acc0 <- values(rast(gdistance::accCost(make_transition(setValues(r, kf), directions = 16),
                                         xy[xy[, 1] == min(xy[, 1]), , drop = FALSE])))[, 1]
  # each cell drains to the neighbour with the lowest accumulated cost; count the cells upstream
  nc <- ncol(r); nr <- nrow(r); n <- ncell(r)
  rowi <- (seq_len(n) - 1) %/% nc + 1; coli <- (seq_len(n) - 1) %% nc + 1
  down <- rep(NA_integer_, n); best <- acc0
  for (dr in -2:2) for (dc in -2:2) if ((dr != 0 || dc != 0) && (max(abs(dr), abs(dc)) == 1 || abs(dr) + abs(dc) == 3)) {
    inside <- rowi + dr >= 1 & rowi + dr <= nr & coli + dc >= 1 & coli + dc <= nc
    nb <- seq_len(n) + dr * nc + dc
    better <- inside & acc0[ifelse(inside, nb, 1)] < best
    down[better] <- nb[better]; best[better] <- acc0[nb[better]]
  }
  upstream <- rep(1, n)
  for (i in order(acc0, decreasing = TRUE)) if (!is.na(down[i])) upstream[down[i]] <- upstream[down[i]] + upstream[i]
  area_km2 <- upstream * (cell / 1000)^2
  reach <- pmax(0, pmin(1, (crest - 0.02 - x) / 0.10))              # the network fades out below the crest
  stream <- area_km2 >= 1 & reach > 0                                # streams draining at least 1 km2
  size <- pmin(1, log(area_km2) / log(600)); size[!stream] <- NA     # 0 at a valley head, 1 for a 600 km2 trunk
  # valley floors along the streams, wider for larger streams, which also sit
  # in broader, deeper valleys
  floor_cell <- rep(FALSE, n); deepen <- rep(0, n); floor_ix <- rep(0, n)
  brk <- seq(0, 1, length.out = 7)
  for (k in 1:6) {
    cl <- stream & size >= brk[k]
    if (!any(cl)) next
    sz <- (brk[k] + brk[k + 1]) / 2
    d <- values(distance(setValues(r, ifelse(cl, 1, NA))))[, 1]
    wf <- 150 + 350 * sz
    floor_cell <- floor_cell | d <= wf
    deepen <- pmax(deepen, 450 * sz * exp(-(d / (1200 + 1800 * sz))^2))
    floor_ix <- pmax(floor_ix, exp(-(d / (wf + cell))^2) * (0.5 + 0.5 * sz))
  }
  # ridges rise from the floors at 5 degrees, steepening to 26 degrees 1.5 km
  # out, and vary in height along their length, which leaves saddles to cross
  dfl <- values(distance(setValues(r, ifelse(floor_cell, 1, NA))))[, 1]
  t0 <- tan(5 * pi / 180); t1 <- tan(26 * pi / 180); dd <- pmin(dfl, 1500)
  rise <- t0 * dd + (t1 - t0) * dd^2 / (2 * 1500) + t1 * pmax(0, dfl - 1500)
  rise <- rise * pmin(1.7, pmax(0.05, 1 + values(smooth_noise(1500, 0.8))[, 1]))
  rough <- (values(smooth_noise(1500, 160))[, 1] + values(smooth_noise(600, 110))[, 1] + values(smooth_noise(250, 35))[, 1]) *
    (0.3 + 0.7 * pmin(1, rise / 400))
  dem <- setValues(r, base + relief * (rise + rough - deepen) * reach) + gentle_noise * setValues(r, 1 - reach)
  valley <- floor_ix * reach
}
if (sim_terrain == "flat") {
  trend <- setValues(r, base)
  dem <- trend + 0.1 * (dem - trend)
}
# ridges between the valleys at 0.12 and 0.22 and between those at 0.50 and
# 0.58, along the line midway between their floors, about 500 m thick and
# open only at the passes (each about 1.4 km wide)
wall <- rep(FALSE, length(x))
if (sim_terrain %in% c("passes1", "passes4")) {
  floor_y <- function(k) v0[k] + 0.04 * sin(2 * pi * 2.6 * x + 1.7 * k)
  for (j in 1:2) {
    kk <- list(c(1, 2), c(3, 4))[[j]]
    mid <- (floor_y(kk[1]) + floor_y(kk[2])) / 2
    u <- pass_u[(j - 1) * 5 + 1:4]
    px <- if (sim_terrain == "passes1") 0.15 + 0.45 * u[1] else seq(0.08, 0.68, length.out = 4) + 0.04 * (u - 0.5)
    open <- apply(abs(outer(x, px, "-")), 1, min) < 0.012
    wall <- wall | (abs(y - mid) < 0.006 & x <= crest & !open)
  }
}
if (sim_terrain == "sierra") {
  # Terrain modelled on a field description of the Yosemite toad's country: high country cut by a
  # few huge river gorges that cannot be crossed; streams that grow smaller, more numerous and more
  # spread out toward their heads; ridges of peaks and saddles between them; steeper in the north,
  # hillier in the low west; a crest closed but for a few passes; some high basins where headwaters
  # meet in a meadow complex; and low-slope ground that lies along the streams, in lines. The stream
  # network is laid out first, and the terrain is built around it.
  sierra <- local({
    n <- ncell(r); oct <- function(w, sd) values(smooth_noise(w, sd))[, 1]
    base <- ifelse(west, 2000 + 1600 * (x / crest)^1.4, 3600 - 2000 * ((x - crest) / (1 - crest))^0.45)
    ph <- runif(4, 0, 2 * pi)
    trunk_y <- function(y0) y0 + 0.035 * sin(8 * x + y0 * 10) + 0.022 * sin(19 * x + ph[1 + (y0 > 0.5)]) + 0.012 * sin(41 * x + ph[3 + (y0 > 0.5)])
    hi <- logistic((base - 2750) / 280)
    # ---- uplands: ridges, peaks and saddles from fractal relief -----------------------------------
    # rougher at high elevation (rock and peaks) than low (forested hills), steeper in the north than
    # the south, and gentler in scattered high basins, where the country is more connected
    hi <- logistic((base - 2750) / 280)
    north <- 0.7 + 0.6 * y
    basin <- 1 - 0.55 * hi * logistic(2.5 * oct(6000, 1))
    big <- oct(3000, 130) + oct(1500, 90)
    upland <- base + (big * (0.55 + 0.65 * hi) * basin + oct(700, 60) * (0.4 + 0.8 * hi)) * north
    
    # ---- streams: water follows the low ground to the western edge, or east of the crest to the eastern edge
    up_r <- setValues(r, upland)
    local <- values(up_r - focal(up_r, focalMat(up_r, 2000, "Gauss"), fun = "sum", na.policy = "omit", fillvalue = 0))[, 1]
    kf <- exp(2.2 * local / sd(local, na.rm = TRUE))
    kf[is.na(kf)] <- 1
    near_trunk <- pmin(abs(y - trunk_y(0.33)), abs(y - trunk_y(0.70)))
    downstream <- pmin(1, pmax(0, (0.55 - x) / 0.25))                        # the two trunk rivers form in the lower half
    kf <- kf * (1 - 0.55 * downstream * exp(-(near_trunk / 0.012)^2))
    kf <- kf * (1 + 200 * exp(-((x - crest) / 0.004)^2))                      # the crest is the divide
    edge <- xy[xy[, 1] == min(xy[, 1]) | xy[, 1] == max(xy[, 1]), , drop = FALSE]
    acc0 <- values(rast(gdistance::accCost(make_transition(setValues(r, kf), directions = 16), edge)))[, 1]
    nc <- ncol(r); nr <- nrow(r)
    rowi <- (seq_len(n) - 1) %/% nc + 1; coli <- (seq_len(n) - 1) %% nc + 1
    down <- rep(NA_integer_, n); best <- acc0
    for (dr in -2:2) for (dc in -2:2) if ((dr != 0 || dc != 0) && (max(abs(dr), abs(dc)) == 1 || abs(dr) + abs(dc) == 3)) {
      inside <- rowi + dr >= 1 & rowi + dr <= nr & coli + dc >= 1 & coli + dc <= nc
      nb <- seq_len(n) + dr * nc + dc
      better <- inside & acc0[ifelse(inside, nb, 1)] < best
      down[better] <- nb[better]; best[better] <- acc0[nb[better]]
    }
    ord_cells <- order(acc0, decreasing = TRUE)
    upstream <- rep(1, n)
    for (i in ord_cells) if (!is.na(down[i])) upstream[down[i]] <- upstream[down[i]] + upstream[i]
    area_km2 <- upstream * (cell / 1000)^2
    stream <- area_km2 >= 0.1                                            # every channel, down to gullies
    water <- area_km2 >= 1.5                                         # streams that carry water through summer
    # stream order (Strahler): 1 at a head; two reaches of the same order make the next order
    sord <- integer(n); mx <- integer(n); cnt <- integer(n)
    for (i in ord_cells[stream[ord_cells]]) {
      o <- if (mx[i] == 0) 1L else if (cnt[i] >= 2) mx[i] + 1L else mx[i]
      sord[i] <- o; j <- down[i]
      if (!is.na(j) && stream[j]) { if (o > mx[j]) { mx[j] <- o; cnt[j] <- 1L } else if (o == mx[j]) cnt[j] <- cnt[j] + 1L }
    }
    omax <- max(sord)
    
    # ---- valleys carved along the streams: small and many at the heads, huge and few downstream ------
    # depth and width grow with the area a stream drains, so a canyon tapers upstream
    size <- pmin(1, pmax(0, log(area_km2 / 1.5) / log(400 / 1.5))); size[!water] <- NA
    brk <- seq(0, 1, length.out = 11)
    incision <- rep(0, n); inc_big <- rep(0, n); dstream <- rep(Inf, n)
    # meadow complexes: a few high basins where headwater streams come together; gentle, wet and well connected
    cand_c <- which(water & area_km2 >= 4 & area_km2 <= 40 & base > 2850 & west & x < crest - 0.05 & y > 0.1 & y < 0.9)
    centres <- integer(0)
    if (length(cand_c)) for (c0 in cand_c[sample.int(length(cand_c))]) {
      if (length(centres) >= 3) break
      if (!length(centres) || min(sqrt(colSums((t(xy[centres, , drop = FALSE]) - xy[c0, ])^2))) > 9000) centres <- c(centres, c0)
    }
    wc <- rep(0, n)
    for (c0 in centres) wc <- pmax(wc, exp(-(((xy[, 1] - xy[c0, 1])^2 + (xy[, 2] - xy[c0, 2])^2) / 1800^2)))
    flat <- 1 - 0.85 * wc
    # distance to the streams that carry water through summer (those draining at least 1.5)
    dwater <- values(distance(setValues(r, ifelse(water, 1, NA))))[, 1]
    dgully <- values(distance(setValues(r, ifelse(stream, 1, NA))))[, 1]
    for (k in 1:10) {
      cl <- water & size >= brk[k]
      if (!any(cl)) next
      sz <- (brk[k] + brk[k + 1]) / 2
      d <- values(distance(setValues(r, ifelse(cl, 1, NA))))[, 1]
      Dk <- (20 + 1100 * sz^2.2) * 1; Wk <- (150 + 1150 * sz^1.3) * 1; Fk <- 60 + 220 * 4 * sz * (1 - sz)                          # floors are widest on mid-sized streams
      incision <- pmax(incision, Dk * pmin(1, pmax(0, 1 - (d - Fk) / Wk)))
      if (sz >= 0.55) inc_big <- pmax(inc_big, Dk * pmin(1, pmax(0, 1 - (d - Fk) / Wk)))
      dstream <- pmin(dstream, pmax(0, d - Fk))
    }
    # fine relief: rock and broken ground away from streams, most at high elevation; smooth near water
    away <- 1 - exp(-dwater / 400)
    # fine relief follows the drainage: every slope falls toward its nearest channel, so low-slope ground
    # lies along the channels, in lines; a little unorganized roughness is added on top
    fine <- (tan(17 * pi / 180) * pmin(dgully, 160) * (0.6 + 0.6 * hi) * (0.3 + 0.7 * away) +
             (oct(170, 18) + oct(100, 10)) * (0.5 + 0.5 * hi)) * north
    # ridges rise from the water, gently at first and then steeply, to crests and peaks whose height
    # varies along the ridge (which leaves saddles); high country is steep and jagged, low country hilly
    t0 <- tan(4 * pi / 180); t1 <- tan(20 * pi / 180); dd <- pmin(dwater, 1200)
    rise <- t0 * dd + (t1 - t0) * dd^2 / (2 * 1200) + t1 * pmax(0, dwater - 1200)
    rise <- rise * pmin(1.7, pmax(0.05, 1 + oct(1500, 0.8))) * (0.25 + 0.4 * hi) * north * basin
    elev <- base + relief * ((upland - base) * (1 - 0.6 * wc) + (rise + fine) * flat - incision * north * (1 - 0.6 * wc) * ifelse(west, 1, 0.35))
    dem <- setValues(r, elev); names(dem) <- "elevation"
    
    
    knob <- values(dem - focal(dem, 11, mean, na.policy = "omit", na.rm = TRUE))[, 1]
    bare <- logistic((knob - 15) / 10) * (0.5 + (1 - 0.5) * hi)
      # plus scattered outcrops, slabs and talus, more of them in the high country
    outcrop <- logistic((oct(120, 1) + 0.7 * oct(250, 1) - 1.2 + 0.6 * hi) / 0.2)
    wet <- pmax(exp(-dwater / 250), 0.85 * wc)                              # water is where the streams and the meadow complexes are
    rock <- pmin(1, pmax(bare, outcrop)) * (1 - 0.9 * exp(-dwater / 200)) * (1 - wc)   # none along the streams and meadows
    passes <- sort(runif(4, 0.08, 0.92))
    near_pass <- apply(abs(outer(y, passes, "-")), 1, min) < 0.02
    driver <- values(distance(setValues(r, ifelse(water & !is.na(size) & size >= 0.8, 1, NA))))[, 1]
    bigriver <- driver < 200                                               # the largest rivers and their gorge bottoms cannot be crossed
    list(dem = dem, wet = wet, rock = rock, closed = (abs(x - crest) < 0.012 & !near_pass) | bigriver,
         driver = driver, inc_big = inc_big, centres = centres)
  })
  dem <- sierra$dem; valley <- sierra$wet
}
names(dem) <- "elevation"
slope <- terrain(dem, "slope", unit = "degrees")
slope <- focal(slope, 3, mean, na.policy = "only", na.rm = TRUE)

# ---- climate, present and future ------------------------------------------------
shadow <- setValues(r, ifelse(west, 1, 0.55))                 # rain shadow east of the crest
shadow <- focal(shadow, focalMat(shadow, 1200, "Gauss"), fun = "sum", na.policy = "omit", fillvalue = 1)
# April 1 snowpack rises with elevation. Warming removes a share of it that
# falls smoothly with elevation, as in the Basin Characterization Model for
# Yosemite (about 90% near 1400 m, under 20% above 3100 m).
n_snow <- smooth_noise(2500, 0.06); n_run <- smooth_noise(3000, 10)
snow_now <- 1600 * logistic((dem - 1700) / 520) * shadow * exp(n_snow)
loss <- if (warmer) clamp(0.98 * exp(-(dem - 1350) / 1700), 0, 0.98) else
  clamp(0.95 * exp(-(dem - 1350) / 950), 0, 0.95)
snow_fut <- snow_now * (1 - loss)
valley_r <- setValues(r, valley)                               # water collects in valley floors
ridge_dry <- if (valleys) setValues(r, 1 - valley) else 0 * valley_r  # interfluves drain fast
runoff_now <- clamp(0.6 * snow_now * (1 - 0.6 * ridge_dry) + 60 * shadow + n_run + 900 * valley_r, 1)
runoff_fut <- clamp(0.6 * snow_fut * (1 - 0.6 * ridge_dry) + 60 * shadow + n_run +
                     900 * valley_r * (1 - 0.6 * loss), 1)
# meadow moisture index on a log scale: a change is relative to how wet a
# meadow is now, so the meadows losing the largest share change the most
moisture_now <- log(snow_now + runoff_now + 20)
moisture_fut <- log(snow_fut + runoff_fut + 20)
temp_now <- 33 - 6.4 * dem / 1000 + 1.5 * (1 - shadow) + smooth_noise(4000, 0.4)
temp_fut <- temp_now + if (warmer) 6.5 else 4.2
forest <- clamp(0.9 * logistic(-(dem - 2800) / 260) * (0.6 + 0.4 * shadow) + smooth_noise(1200, 0.12), 0, 1)

if (sim_terrain == "sierra") {
  # water is where the streams and meadow complexes are, fed by the snow of the country around; forest
  # holds some moisture away from them, bare high ground none
  supply <- function(s) 0.6 * focal(s, focalMat(s, 1500, "Gauss"), fun = "sum", na.policy = "omit", fillvalue = 0) + 150
  wet_r <- setValues(r, sierra$wet)
  runoff_now <- supply(snow_now) * (wet_r + 0.25 * forest) + 5
  runoff_fut <- supply(snow_fut) * (wet_r + 0.25 * forest) + 5
  moisture_now <- log(20 + runoff_now); moisture_fut <- log(20 + runoff_fut)
}
env <- c(snow_now, runoff_now, moisture_now, temp_now, slope, forest)
names(env) <- c("snowpack", "runoff", "moisture", "summer_temp", "slope", "forest")
env_future <- c(snow_fut, runoff_fut, moisture_fut, temp_fut, slope, forest)
names(env_future) <- names(env)

# ---- resistance: two components, blended 80:20 in the "true" model -------------------
res_slope <- 1 + 99 * (1 - exp(-slope / 16))^2
res_cover <- 1 + 99 * (1 - forest)^1.5
resistance <- 0.8 * res_slope + 0.2 * res_cover
resistance_fut <- resistance
if (valleys) {
  # dry ground resists movement; dryness is scaled to today's range. The
  # landscape file keeps the slope component separately (resistance_slope).
  mrng <- global(moisture_now, range, na.rm = TRUE)
  dry <- function(m) clamp((mrng[[2]] - m) / (mrng[[2]] - mrng[[1]]), 0, 1.5)
  resistance <- 0.35 * res_slope + 0.05 * res_cover + 0.6 * (1 + 199 * dry(moisture_now)^3)
  resistance_fut <- 0.35 * res_slope + 0.05 * res_cover + 0.6 * (1 + 199 * dry(moisture_fut)^3)
  if (sim_terrain == "sierra") {
    # The surface given to the analysis ("resistance_slope" in the landscape file) is slope and bare
    # rock, like the toad's published slope-and-vegetation surface. The true surface is slope and
    # dryness: ground grows exponentially harder away from water, most of all in the high country.
    res_slope <- clamp(10^(0.95 + 0.1 * slope + 1.5 * setValues(r, sierra$rock)), 1, 5e5)
    resistance <- clamp(10^(1.45 + 0.1 * slope + 1.6 * dry(moisture_now)), 1, 5e5)
    resistance_fut <- clamp(10^(1.45 + 0.1 * slope + 1.6 * dry(moisture_fut)), 1, 5e5)
  }
  if (sim_terrain == "canyons") {
    # tenfold for every 10 degrees of slope, as in the toad's surface, and held
    # just under the barrier value, so that no ground is impassable; in the true
    # surface the driest ground today costs ten times more than the wettest
    res_slope <- clamp(10^(1.45 + 0.1 * slope), 1, 5e5)
    resistance <- clamp(res_slope * 10^dry(moisture_now), 1, 5e5)
    resistance_fut <- clamp(res_slope * 10^dry(moisture_fut), 1, 5e5)
  }
}
# the escarpment is impassable except at three passes over the crest
passes <- c(0.18, 0.5, 0.83)
near_pass <- setValues(r, apply(abs(outer(y, passes, "-")), 1, min) < 0.03)
ridge <- (slope > 33 & !near_pass) | setValues(r, wall)
if (sim_terrain == "canyons") ridge <- setValues(r, FALSE)             # steep ground is costly there, not closed
if (sim_terrain == "sierra") {
  # cliffs, the crest away from its passes, and the largest rivers are closed: set just under the
  # barrier value, so that no meadow is cut off and no route is found through them
  ridge <- setValues(r, FALSE)
  shut <- slope >= 40 | setValues(r, sierra$closed)
  resistance[shut] <- 5e5; resistance_fut[shut] <- 5e5; res_slope[shut] <- 5e5
}
resistance[ridge] <- 1e6; resistance_fut[ridge] <- 1e6; res_slope[ridge] <- 1e6; res_cover[ridge] <- 1e6
names(resistance) <- "resistance"; names(res_slope) <- "resistance_slope"; names(res_cover) <- "resistance_cover"

# ---- meadows: 14 in the foothills, 52 on the western slope, 14 east of the crest ----
ok <- values(slope)[, 1] < 9 & values(dem)[, 1] < 3450 & y > 0.05 & y < 0.95 & x > 0.04 & x < 0.97 & !wall
el <- values(dem)[, 1]
place <- function(cand, n, gap, have = integer(0)) {
  pick <- have
  for (c0 in sample(cand)) {
    if (!length(pick) || min(sqrt(colSums((t(xy[pick, , drop = FALSE]) - xy[c0, ])^2))) > gap) pick <- c(pick, c0)
    if (length(pick) == length(have) + n) break
  }
  pick
}
pick <- place(which(ok & !west & el > 1700), 14, 2200)
pick <- place(which(ok & west & el > 1000 & el < 1500 & x < 0.3), 14, 3000, pick)
west_ok <- which(ok & west & el >= 1500)
if (valleys) {                                                        # most meadows sit on valley floors
  pick <- place(west_ok[valley[west_ok] > if (sim_terrain == "canyons") 0.3 else 0.6], 38, 2000, pick)
  pick <- place(west_ok, 80 - length(pick), 2500, pick)
} else {
  pick <- place(west_ok, 52, 3000, pick)
}
if (sim_terrain == "sierra") {
  # meadows lie on wet, gentle ground between the main gorges, never down in them, and in clusters
  suit <- ok & !sierra$closed & sierra$wet > 0.6 & sierra$driver > 1500 & sierra$inc_big < 60
  dist_to <- function(cells, c0) sqrt((xy[cells, 1] - xy[c0, 1])^2 + (xy[cells, 2] - xy[c0, 2])^2)
  place_clusters <- function(cand, n_tot, centres, n_new, spacing, radius, gap) {
    cen <- centres
    for (c0 in cand[sample.int(length(cand))]) {
      if (length(cen) >= length(centres) + n_new) break
      if (!length(cen) || min(dist_to(cen, c0)) > spacing) cen <- c(cen, c0)
    }
    pick <- integer(0)
    for (round in 1:8) for (c0 in cen) {                       # deal meadows to the clusters in turn
      if (length(pick) >= n_tot) break
      near <- setdiff(cand[dist_to(cand, c0) < radius], pick)
      if (length(pick) && length(near)) near <- near[vapply(near, function(z) min(dist_to(pick, z)) > gap, logical(1))]
      if (length(near)) pick <- c(pick, near[sample.int(length(near), 1)])
    }
    pick
  }
  pick_e <- place_clusters(which(suit & !west & el > 1700), 14, integer(0), 4, 5000, 2000, 700)
  pick_w <- place_clusters(which(suit & west), 80 - length(pick_e), sierra$centres, 16 - length(sierra$centres), 6000, 2500, 700)
  pick <- c(pick_e, pick_w)
}
pick <- pick[order(xy[pick, 1])]
sites <- st_as_sf(data.frame(site = sprintf("M%02d", seq_along(pick)), xy[pick, , drop = FALSE]),
                  coords = c("x", "y"), crs = crs_local)
sites$elevation <- round(extract(dem, vect(sites))[, 2])
sxy <- st_coordinates(sites); sx <- sxy[, 1] / 60000; sy <- sxy[, 2] / 40000
canyon_y <- function(y0, x) y0 + 0.035 * sin(8 * x + y0 * 10)          # canyon centerlines
high <- sites$elevation >= (if (sim_terrain == "sierra") 2750 else 2350) | sx > 0.82 + 0.025 * sin(2 * pi * 1.4 * sy + 1)
sites$lineage <- ifelse(high, ifelse(sy > canyon_y(0.70, sx), "North", "East"),
                        ifelse(sy > canyon_y(0.33, sx), "West", "South"))
# A meadow surrounded by another lineage looks odd on a map; swap the most
# out-of-place South and East meadows so each lineage forms one cluster
nn_share <- function(i, l) {
  d <- sqrt(colSums((t(sxy) - sxy[i, ])^2)); nb <- order(d)[2:6]
  mean(sites$lineage[nb] == l)
}
odd_s <- which(sites$lineage == "South"); odd_e <- which(sites$lineage == "East")
s_out <- odd_s[which.max(sapply(odd_s, nn_share, l = "East"))]
e_out <- odd_e[which.max(sapply(odd_e, nn_share, l = "South"))]
if (nn_share(s_out, "East") > 0.5) {
  sites$lineage[c(s_out, e_out)] <- sites$lineage[c(e_out, s_out)]
}
message(nrow(sites), " meadows, ", paste(range(sites$elevation), collapse = "-"), " m; lineages: ",
        paste(names(table(sites$lineage)), table(sites$lineage), collapse = ", "))

# ---- migration matrix ----------------------------------------------------------------
tr <- make_transition(resistance, barrier = 1e6)
pair_cost <- function(tr) {
  acc <- accumulated_cost(tr, sites)
  cm <- sapply(sites$site, function(i) extract(acc[[i]], vect(sites))[, 2])
  dimnames(cm) <- list(sites$site, sites$site)
  if (sim_routes == "all") {
    # soft minimum over the routes that cross the line midway between two
    # meadows (see SIM_ROUTES above). The line spans the landscape and is
    # sampled every half cell, so that every route crosses a sampled cell.
    av <- values(acc); pxy <- st_coordinates(sites); half <- res(acc)[1] / 2
    tt <- seq(-75000, 75000, by = half)
    for (i in 1:(nrow(pxy) - 1)) for (j in (i + 1):nrow(pxy)) {
      a <- pxy[i, ]; b <- pxy[j, ]; D <- sqrt(sum((b - a)^2)); mid <- (a + b) / 2
      u <- c(-(b - a)[2], (b - a)[1]) / D
      cl <- unique(cellFromXY(acc, cbind(mid[1] + tt * u[1], mid[2] + tt * u[2])))
      s <- av[cl[!is.na(cl)], i] + av[cl[!is.na(cl)], j]; s <- s[is.finite(s)]
      if (!length(s)) next
      tau <- route_tol * min(s)
      cm[i, j] <- cm[j, i] <- min(s) - tau * log(sum(exp(-(s - min(s)) / tau)))
    }
  }
  cm
}
cost <- pair_cost(tr)
wet <- extract(moisture_now, vect(sites))[, 2]
wet_z <- (wet - mean(wet)) / sd(wet)
np <- nrow(sites)
lin <- sites$lineage
# Water stress: how far a meadow falls short of the wettest meadow today.
# Migrants leave a stressed meadow for wetter neighbors; the more stressed
# their meadow, the stronger the pull. Each lineage has its own strength.
beta <- c(West = 1.3, South = 1.4, North = 1.1, East = 1.2)[lin]
wmax <- max(wet)
stress <- function(w) pmax(0, (wmax - w) / sd(wet))
cost_scale <- quantile(cost[is.finite(cost) & cost > 0], 0.12) * kernel_scale
kernel <- function(cost) {                                           # m[i, j]: into i from j
  b <- exp(-cost / cost_scale)
  b[!is.finite(b)] <- 0
  b[outer(lin, lin, "!=")] <- b[outer(lin, lin, "!=")] * 0.9          # slightly fewer between lineages
  b
}
base <- kernel(cost)
pull <- function(w, base) {
  dz <- outer(w, w, "-") / sd(wet)                                     # destination i wetter than source j
  # the pull saturates, so very dry meadows cannot send unlimited migrants
  base * exp(2 * tanh(sweep(pmax(dz, 0), 2, beta * stress(w), "*") / 3) - 0.3 * pmax(-dz, 0))
}
if (valleys) {
  # total flow between two meadows follows route cost; the direction of flow
  # follows water stress: m[i, j] = base * (1 + h_j - h_i), with h = b * stress
  # rising without a plateau as meadows dry
  b_lin <- c(West = 0.30, South = 0.33, North = 0.24, East = 0.27)[lin]
  pull <- function(w, base) {
    h <- b_lin * pmax(0, (wmax - w) / sd(wet))
    base * pmax(0.05, 1 + outer(-h, h, "+"))
  }
}
raw_now <- pull(wet, base)
diag(raw_now) <- 0
k_mig <- 0.06 / max(rowSums(raw_now))
m <- raw_now * k_mig
diag(m) <- 1 - rowSums(m)

# ---- Wright-Fisher drift and migration, 1000 biallelic SNPs -----------------------------
nloc <- 1500; N <- 150; gens <- 500
# lineages start from diverged ancestral gene pools (Balding-Nichols, F = 0.02)
p0 <- rbeta(nloc, 0.6, 0.6)
anc <- sapply(unique(lin), function(l) rbeta(nloc, p0 * (1 / 0.02 - 1), (1 - p0) * (1 / 0.02 - 1)))
p <- t(anc[, match(lin, unique(lin))])
for (g in seq_len(gens)) {
  p <- pmin(pmax(m %*% p, 0), 1)                                   # guard against rounding past 0 or 1
  p[] <- rbinom(length(p), 2 * N, p) / (2 * N)
}
n_ind <- 8
geno <- do.call(rbind, lapply(seq_len(np), function(i) {
  matrix(rbinom(n_ind * nloc, 2, rep(p[i, ], each = n_ind)), n_ind, nloc)
}))
geno <- geno[, apply(geno, 2, function(v) length(unique(v)) > 1)]
geno[sample(length(geno), round(0.03 * length(geno)))] <- NA          # 3% missing calls
ind <- sprintf("%s_%02d", rep(sites$site, each = n_ind), rep(seq_len(n_ind), np))
pop <- rep(sites$site, each = n_ind)
loci <- sprintf("snp%03d", seq_len(ncol(geno)))
message(ncol(geno), " polymorphic SNPs for ", length(ind), " individuals")

# ---- genotype files ---------------------------------------------------------------------
dir.create(out, showWarnings = FALSE, recursive = TRUE)
a1 <- ifelse(is.na(geno), -9, ifelse(geno == 2, 2, 1))     # STRUCTURE: alleles coded 1 and 2
a2 <- ifelse(is.na(geno), -9, ifelse(geno >= 1, 2, 1))
writeLines(c(paste(loci, collapse = " "),
             unlist(lapply(seq_along(ind), function(k) c(
               paste(ind[k], pop[k], paste(a1[k, ], collapse = " ")),
               paste(ind[k], pop[k], paste(a2[k, ], collapse = " ")))))),
           file.path(out, "example.str"))
gp <- ifelse(is.na(geno), "0000", ifelse(geno == 0, "0101", ifelse(geno == 1, "0102", "0202")))
gen_lines <- c("Simulated toad meadows (corridoR example)", loci)
for (s in sites$site) {
  k <- which(pop == s)
  gen_lines <- c(gen_lines, "Pop", paste0(ind[k], " , ", apply(gp[k, , drop = FALSE], 1, paste, collapse = " ")))
}
writeLines(gen_lines, file.path(out, "example.gen"))
gt <- ifelse(is.na(geno), "./.", ifelse(geno == 0, "0/0", ifelse(geno == 1, "0/1", "1/1")))
writeLines(c("##fileformat=VCFv4.2", "##source=corridoR simulated example",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ind), collapse = "\t"),
             vapply(seq_along(loci), function(j) paste(c("chr1", j * 1000, loci[j], "A", "G", ".", "PASS", ".", "GT",
                                                         gt[, j]), collapse = "\t"), "")),
           file.path(out, "example.vcf"))
write.table(data.frame(ind, pop), file.path(out, "popmap.txt"), quote = FALSE, row.names = FALSE,
            col.names = FALSE, sep = "\t")

# ---- rasters and sites -------------------------------------------------------------------
gd <- c("COMPRESS=DEFLATE", "PREDICTOR=3")
writeRaster(c(dem, resistance, res_slope, res_cover), file.path(out, "landscape.tif"), overwrite = TRUE,
            gdal = gd, datatype = "FLT4S")
writeRaster(env, file.path(out, "env_present.tif"), overwrite = TRUE, gdal = gd, datatype = "FLT4S")
writeRaster(env_future, file.path(out, "env_future.tif"), overwrite = TRUE, gdal = gd, datatype = "FLT4S")
st_write(sites, file.path(out, "sites.gpkg"), delete_dsn = TRUE, quiet = TRUE,
         dataset_options = "VERSION=1.2")                            # readable by older GDAL
# time since each pair of lineages split (thousand years), as in Maier et al. (2019)
write.csv(data.frame(lineage1 = c("North", "North", "North", "East", "East", "West"),
                     lineage2 = c("East", "West", "South", "West", "South", "South"),
                     tmrca = c(720, 720, 720, 300, 420, 420)),
          file.path(out, "lineage_tmrca.csv"), row.names = FALSE)
# the same migration model under future moisture, for checking forecasts
wet_f <- extract(moisture_fut, vect(sites))[, 2]
base_fut <- base
if (valleys) base_fut <- kernel(pair_cost(make_transition(resistance_fut, barrier = 1e6)))  # drier ground costs more
raw_fut <- pull(wet_f, base_fut); diag(raw_fut) <- 0
saveRDS(c(list(migration_now = raw_now * k_mig, migration_future = raw_fut * k_mig, wet = wet,
               wet_future = wet_f, beta = beta, scenario = scenario,
               outside_range = mean(wet_f < min(wet) | wet_f > max(wet))),
          if (nzchar(sim_terrain)) list(terrain = sim_terrain, relief = relief, routes = sim_routes,
                                        route_tol = route_tol, cost = cost)),
        if (out == "inst/extdata") "data-raw/simulation_truth.rds" else file.path(out, "simulation_truth.rds"))
message("done")
