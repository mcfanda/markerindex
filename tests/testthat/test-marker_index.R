library(testthat)

test_that("orthogonal case matches Table 1 of the paper", {
  L <- matrix(c(
    .70,  .10,  .06,
    .70,  .35,  .35,
    .42,  .01,  .01,
    .40,  .31,  .22,
    .60,  .10, -.10,
    .60,  .50,  .40,
    .70,  .70,  .01,
    .21,  .70,  .10
  ), ncol = 3, byrow = TRUE,
     dimnames = list(paste0("V", 1:8), paste0("F", 1:3)))

  MI <- markerindex::marker_index(L)

  # Expected Marker Index on F1 reported in the paper (Table 1)
  expected_F1 <- c(.68, .42, .42, .29, .58, .25, .24, -.06)
  expect_equal(unname(MI[, "F1"]), expected_F1, tolerance = 1e-2)
  expect_equal(dim(MI), c(8, 3))
  expect_equal(rownames(MI), paste0("V", 1:8))
})

test_that("orthogonal formula reduces to the closed form (Phi = I)", {
  L <- matrix(c(.7, .2, .1, .3, .6, .0), ncol = 3, byrow = TRUE)
  MI <- markerindex::marker_index(L, digits = 10)
  # MI_ik = 1 - sqrt(1 - 2*a_ik + h_i^2)  for a_ik >= 0
  h2 <- rowSums(L^2)
  closed <- 1 - sqrt(1 - 2 * L + h2)
  expect_equal(unname(MI), unname(closed), tolerance = 1e-8)
})

test_that("negative primary loadings are reflected", {
  Lpos <- matrix(c(.7, .2), ncol = 2)
  Lneg <- matrix(c(-.7, .2), ncol = 2)
  # Reflecting -.7 -> .7 makes the marker index on F1 identical
  expect_equal(markerindex::marker_index(Lpos)[1, 1],
               markerindex::marker_index(Lneg)[1, 1])
})

test_that("oblique Phi enters the generalized distance", {
  L <- matrix(c(.6, .3), ncol = 2, dimnames = list("V1", c("F1", "F2")))
  Phi <- matrix(c(1, .5, .5, 1), 2, 2)
  d <- c(1, 0) - c(.6, .3)
  expected <- 1 - sqrt(as.numeric(t(d) %*% Phi %*% d))
  expect_equal(markerindex::marker_index(L, Phi = Phi, digits = 10)[1, 1],
               round(expected, 10))
})

test_that("Phi dimension mismatch is an error", {
  L <- matrix(c(.6, .3, .2, .5), ncol = 2)
  expect_error(markerindex::marker_index(L, Phi = diag(3)), "do not match")
})

test_that("invalid input type is rejected", {
  expect_error(markerindex::marker_index("not a matrix"), "must be")
})

test_that("marker_index returns a markerindex object", {
  L <- matrix(c(.7, .2, .1, .3, .6, .0), ncol = 3, byrow = TRUE)
  MI <- markerindex::marker_index(L)
  expect_s3_class(MI, "markerindex")
  expect_true(is.matrix(MI))
})

test_that("summary() dispatches and picks best factor and flags threshold", {
  L <- matrix(c(
    .70,  .10,  .06,
    .21,  .70,  .10,
    .06,  .10,  .70
  ), ncol = 3, byrow = TRUE,
     dimnames = list(paste0("V", 1:3), paste0("F", 1:3)))
  s <- summary(markerindex::marker_index(L))

  expect_s3_class(s, "data.frame")
  expect_equal(s$variable, paste0("V", 1:3))
  expect_equal(s$factor, c("F1", "F2", "F3"))
  expect_true(all(s$marker))
})

test_that("best selects the top K markers per factor", {
  L <- matrix(c(
    .70,  .10,  .06,   # V1 -> F1, MI high
    .40,  .05,  .05,   # V2 -> F1, MI lower
    .30,  .02,  .02,   # V3 -> F1, MI lowest
    .05,  .70,  .10,   # V4 -> F2
    .06,  .10,  .70    # V5 -> F3
  ), ncol = 3, byrow = TRUE,
     dimnames = list(paste0("V", 1:5), paste0("F", 1:3)))
  MI <- markerindex::marker_index(L)
  s  <- summary(MI, best = 2)

  # F1 has 3 assigned items -> only the best 2 are markers
  f1 <- s[s$factor == "F1", ]
  expect_equal(sum(f1$marker), 2L)
  expect_true(s$marker[s$variable == "V1"])   # highest MI on F1
  expect_true(s$marker[s$variable == "V2"])
  expect_false(s$marker[s$variable == "V3"])  # lowest MI on F1, dropped
})

test_that("best flags all items when a factor has fewer than K", {
  L <- matrix(c(
    .70,  .10,  .06,
    .21,  .70,  .10,
    .06,  .10,  .70
  ), ncol = 3, byrow = TRUE,
     dimnames = list(paste0("V", 1:3), paste0("F", 1:3)))
  # Each factor has a single assigned item; best = 3 cannot be satisfied,
  # so all items of each factor are flagged.
  s <- summary(markerindex::marker_index(L), best = 3)
  expect_true(all(s$marker))
})

test_that("best ignores threshold", {
  # Low loadings: threshold rule would flag nothing, but best still selects.
  L <- matrix(c(.20, .0, .0, .15), ncol = 2, byrow = TRUE,
              dimnames = list(paste0("V", 1:2), paste0("F", 1:2)))
  MI <- markerindex::marker_index(L)
  expect_false(any(summary(MI)$marker))
  expect_true(all(summary(MI, best = 1)$marker))
})

test_that("best rejects invalid values", {
  L <- matrix(c(.7, .1, .1, .7), ncol = 2, byrow = TRUE)
  MI <- markerindex::marker_index(L)
  expect_error(summary(MI, best = -1), "non-negative integer")
  expect_error(summary(MI, best = c(1, 2)), "non-negative integer")
})

test_that("threshold controls the marker flag", {
  L <- matrix(c(.30, .0, .0, .30), ncol = 2, byrow = TRUE)
  s_low  <- summary(markerindex::marker_index(L), threshold = 0.10)
  s_high <- summary(markerindex::marker_index(L), threshold = 0.90)
  expect_true(all(s_low$marker))
  expect_false(any(s_high$marker))
})
