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

test_that("summary_marker_index picks best factor and flags threshold", {
  L <- matrix(c(
    .70,  .10,  .06,
    .21,  .70,  .10,
    .06,  .10,  .70
  ), ncol = 3, byrow = TRUE,
     dimnames = list(paste0("V", 1:3), paste0("F", 1:3)))
  s <- markerindex::summary_marker_index(markerindex::marker_index(L))

  expect_s3_class(s, "data.frame")
  expect_equal(s$variable, paste0("V", 1:3))
  expect_equal(s$factor, c("F1", "F2", "F3"))
  expect_true(all(s$marker))
})

test_that("threshold controls the marker flag", {
  L <- matrix(c(.30, .0, .0, .30), ncol = 2, byrow = TRUE)
  s_low  <- markerindex::summary_marker_index(
    markerindex::marker_index(L), threshold = 0.10)
  s_high <- markerindex::summary_marker_index(
    markerindex::marker_index(L), threshold = 0.90)
  expect_true(all(s_low$marker))
  expect_false(any(s_high$marker))
})
