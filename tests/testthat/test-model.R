test_that("pair_weights down-weights frequent sites and sums to one", {
  w <- pair_weights(c("a", "a", "a", "b"), c("b", "c", "d", "c"))
  expect_equal(sum(w), 1)
  expect_lt(w[1], w[4])                      # pairs with the busy site "a" weigh less
})

test_that("vif_select keeps the more important of collinear features", {
  set.seed(1)
  x <- rnorm(100)
  X <- data.frame(a = x, b = x + rnorm(100, sd = 0.01), c = rnorm(100))
  expect_equal(sort(vif_select(X, c(a = 1, b = 2, c = 0.5), 10)), c("b", "c"))
})

test_that("select_bandwidth prefers the informative bandwidth", {
  skip_if_not_installed("ranger")
  set.seed(2)
  n <- 200
  good <- data.frame(from = paste0("s", 1:n), to = paste0("t", 1:n), snow = rnorm(n))
  bad <- data.frame(from = paste0("s", 1:n), to = paste0("t", 1:n), snow = rnorm(n))
  y <- good$snow + rnorm(n, sd = 0.2)
  sel <- select_bandwidth(list(bad = bad, good = good), y, list(climate = "snow"), num.trees = 100,
                          folds = 3, min.node.size = 5)
  expect_equal(unname(attr(sel, "best")), "good")
})

test_that("fit_connectivity fits, reports and projects", {
  skip_if_not_installed("Cubist")
  set.seed(3)
  n <- 250
  d <- data.frame(snow = rnorm(n), dist = runif(n))
  d$runoff <- d$snow + rnorm(n, sd = 0.2)
  d$temp <- -d$snow + rnorm(n, sd = 0.5)
  y <- 0.03 * d$snow + 0.05 * d$dist + rnorm(n, sd = 0.005)
  m <- fit_connectivity(d, y, list(climate = c("snow", "runoff", "temp")),
                        committees = c(1, 5), neighbors = c(0, 3), folds = 5)
  expect_s3_class(m, "corridor_model")
  expect_gt(m$best$Rsquared, 0.8)
  expect_true("dist" %in% m$vars)
  expect_output(print(m), "corridor_model")
  p_now <- predict(m, d)
  expect_length(p_now, n)
  p_fut <- predict(m, transform(d, snow = snow + 1, runoff = runoff + 1, temp = temp - 1))
  expect_gt(mean(p_fut - p_now), 0)          # more snow, higher response
})

test_that("cross-validation keeps both directions of a pair in one fold", {
  d <- data.frame(from = c("a", "a", "b", "b", "c", "c"), to = c("b", "c", "a", "c", "a", "b"))
  set.seed(1)
  f <- pair_folds(d, 3)
  key <- paste(pmin(d$from, d$to), pmax(d$from, d$to))
  expect_true(all(tapply(f, key, function(v) length(unique(v))) == 1))
  expect_length(unique(f), 3)
})

test_that("cross-validation by site keeps held-out sites out of training", {
  sites <- sprintf("s%02d", 1:12)
  pr <- t(combn(sites, 2))
  d <- data.frame(from = c(pr[, 1], pr[, 2]), to = c(pr[, 2], pr[, 1]))
  set.seed(4)
  f <- pair_folds(d, 4, block = "site")
  sf <- attr(f, "site_fold")
  key <- paste(pmin(d$from, d$to), pmax(d$from, d$to))
  expect_true(all(tapply(f, key, function(v) length(unique(v))) == 1))   # both directions together
  expect_true(all(f == sf[, 1] | f == sf[, 2]))                           # tested in a fold of one of its sites
  for (k in 1:4) {
    tr <- fold_train(f, k)
    held <- unique(c(d$from[sf[, 1] == k], d$to[sf[, 2] == k]))
    expect_false(any(d$from[tr] %in% held | d$to[tr] %in% held))        # no held-out site in training
    expect_false(any(tr & f == k))
  }
  expect_error(pair_folds(data.frame(x = 1:5), 2, block = "site"), "from")
  expect_error(pair_folds(d, 20, block = "site"), "at least as many sites")
})

test_that("fit_connectivity cross-validates by site", {
  skip_if_not_installed("Cubist")
  set.seed(5)
  sites <- sprintf("s%02d", 1:15)
  pr <- t(combn(sites, 2))
  d <- data.frame(from = pr[, 1], to = pr[, 2], snow = rnorm(nrow(pr)), dist = runif(nrow(pr)))
  y <- 0.03 * d$snow + 0.05 * d$dist + rnorm(nrow(d), sd = 0.005)
  m <- fit_connectivity(d, y, list(climate = "snow"), committees = 1, neighbors = 0, folds = 5,
                        block = "site")
  expect_equal(m$block, "site")
  expect_false(anyNA(m$cv_pred))
  expect_gt(m$best$Rsquared, 0.5)
  expect_output(print(m), "by site")
})

test_that("extrapolation flags features outside the fitted range", {
  skip_if_not_installed("Cubist")
  set.seed(4)
  n <- 200
  d <- data.frame(from = paste0("a", 1:n), to = paste0("b", 1:n), snow = rnorm(n), dist = runif(n))
  d$runoff <- d$snow + rnorm(n, sd = 0.2)
  d$temp <- -d$snow + rnorm(n, sd = 0.5)
  y <- 0.03 * d$snow + 0.05 * d$dist + rnorm(n, sd = 0.005)
  m <- fit_connectivity(d, y, list(climate = c("snow", "runoff", "temp")),
                        committees = 1, neighbors = 0, folds = 5)
  e0 <- extrapolation(m, d)                       # the data the model was fit to
  expect_named(e0, c("from", "to", "outside", "beyond", "feature"))
  expect_equal(nrow(e0), n)
  expect_true(all(e0$outside == 0))
  expect_true(all(is.na(e0$feature)))
  e1 <- extrapolation(m, transform(d, dist = dist + 10))
  expect_true(all(e1$outside > 0))
  expect_true(all(e1$feature == "dist"))
  expect_true(all(e1$beyond > 5))                 # about ten times the fitted range of dist
  expect_equal(unname(attr(e1, "features")["dist"]), 1)
  expect_equal(predict(m, d), stats::predict(m$fit, corridoR:::project_features(m, d)[, m$vars, drop = FALSE],
                                             neighbors = m$neighbors))
  m$train_range <- NULL
  expect_error(extrapolation(m, d), "earlier version")
})
