# =============================================================================
# MARKER INDEX (Gallucci, M., & Perugini, M., 2007)
# "The Marker Index: A new method of selection of marker variables
#  in factor analysis". TPM - Testing, Psychometrics, Methodology
#  in Applied Psychology, 14(1), 3-25.
#
# General implementation, valid for ANY rotation (orthogonal, e.g. varimax,
# quartimax, ... or oblique, e.g. oblimin, promax, ...) starting from an
# object returned by psych::fa() / psych::principal().
#
# -----------------------------------------------------------------------------
# THEORETICAL BACKGROUND
# -----------------------------------------------------------------------------
# For an ORTHOGONAL solution, the Marker Index of variable i on factor k is
# defined (Eq. 1 in the paper) as the complement of the Euclidean distance
# between the variable's loading vector a_i = (a_i1,...,a_iK) and the vertex
# of factor k, f_k = (0,...,1,...,0):
#
#     MI_ik = 1 - sqrt( (1 - a_ik)^2 + sum_{p != k} a_ip^2 )
#           = 1 - sqrt( 1 - 2*a_ik + h_i^2 )     (h_i^2 = communality)
#
# For an OBLIQUE solution (Appendix A of the paper), a generalized Euclidean
# distance is used, which accounts for the factor correlation matrix Phi:
#
#     MI_ik = 1 - sqrt( (f_k - a_i)' %*% Phi %*% (f_k - a_i) )
#
# This latter formula is the one implemented below: for orthogonal rotations
# Phi = identity matrix, and the formula reduces exactly to Eq. 1, so a
# SINGLE FUNCTION handles both cases.
#
# Note on sign: if the primary loading a_ik is negative, the variable's
# vector is "reflected" (multiplied by -1) before the computation, as done
# in the authors' original SAS macro (Appendix C, which uses abs(Factor[i])
# on the target loading). This ensures that a reverse-keyed item is still
# correctly recognized as a good marker.
#
# The Marker Index theoretically ranges between 1 - sqrt(2) (~ -0.414) and 1.
# The authors suggest .40 as an indicative minimum threshold for considering
# a variable a good marker (equivalent to a perfectly simple item with a
# primary loading of .40).
# =============================================================================

#' Compute the Marker Index (Gallucci & Perugini, 2007)
#'
#' Computes the Marker Index of each variable on each factor of a factor
#' analytic solution. The Marker Index is the complement of the (generalized)
#' Euclidean distance between a variable's loading vector and the vertex of a
#' factor. A single, general implementation handles both orthogonal rotations
#' (where the factor correlation matrix `Phi` is the identity) and oblique
#' rotations (where `Phi` is the estimated factor correlation matrix).
#'
#' @param fa_object An object returned by [psych::fa()], `psych::fa.poly()`,
#'   [psych::principal()] (classes `"psych"`/`"fa"`/`"principal"`), OR
#'   directly a matrix/data.frame of loadings (variables x factors).
#' @param use For oblique solutions, which loading matrix to use:
#'   `"pattern"` (default, recommended by the authors: `fa_object$loadings`) or
#'   `"structure"` (`fa_object$Structure`, if available). For orthogonal
#'   solutions, pattern and structure coincide.
#' @param Phi Factor correlation matrix. If `NULL` (default) it is taken
#'   automatically from `fa_object$Phi` when present (oblique rotations,
#'   e.g. oblimin/promax); otherwise the identity matrix is used
#'   (orthogonal rotations, e.g. varimax/quartimax, or no rotation).
#' @param digits Number of decimal places for rounding the output.
#'
#' @return A matrix (variables x factors) with the Marker Index of each
#'   variable on each factor, with class `c("markerindex", "matrix",
#'   "array")`. Call [summary()][summary.markerindex] on the result to obtain,
#'   for each variable, its best-marked factor and a marker flag.
#'
#' @references
#' Gallucci, M., & Perugini, M. (2007). The Marker Index: A new method of
#' selection of marker variables in factor analysis. *TPM - Testing,
#' Psychometrics, Methodology in Applied Psychology*, 14(1), 3-25.
#'
#' @seealso [summary.markerindex()]
#'
#' @examples
#' # Numerical check against Table 1 of the paper (orthogonal solution)
#' L <- matrix(c(
#'   .70,  .10,  .06,
#'   .70,  .35,  .35,
#'   .42,  .01,  .01,
#'   .40,  .31,  .22,
#'   .60,  .10, -.10,
#'   .60,  .50,  .40,
#'   .70,  .70,  .01,
#'   .21,  .70,  .10
#' ), ncol = 3, byrow = TRUE,
#'    dimnames = list(paste0("V", 1:8), paste0("F", 1:3)))
#' marker_index(L)
#'
#' \donttest{
#' if (requireNamespace("psych", quietly = TRUE)) {
#'   library(psych)
#'   fa_ortho <- fa(bfi[, 1:25], nfactors = 5, rotate = "varimax", fm = "ml")
#'   marker_index(fa_ortho)
#'
#'   fa_obli <- fa(bfi[, 1:25], nfactors = 5, rotate = "oblimin", fm = "ml")
#'   marker_index(fa_obli)   # automatically uses fa_obli$Phi
#' }
#' }
#'
#' @export
marker_index <- function(fa_object,
                         use = c("pattern", "structure"),
                         Phi = NULL,
                         digits = 3) {

  use <- match.arg(use)

  # ---------------------------------------------------------------------
  # 1. Extract the loading matrix
  # ---------------------------------------------------------------------
  if (inherits(fa_object, "psych")) {
    if (use == "structure") {
      if (is.null(fa_object$Structure)) {
        warning("Structure matrix not available in this object; ",
                "using the pattern matrix (fa_object$loadings) instead.")
        L <- unclass(fa_object$loadings)
      } else {
        L <- unclass(fa_object$Structure)
      }
    } else {
      L <- unclass(fa_object$loadings)
    }
    if (is.null(Phi)) Phi <- fa_object$Phi   # NULL for orthogonal rotations
  } else if (is.matrix(fa_object) || is.data.frame(fa_object)) {
    L <- as.matrix(fa_object)
  } else {
    stop("fa_object must be a psych::fa/principal object, or ",
         "a matrix/data.frame of loadings (variables x factors).")
  }

  L <- as.matrix(L)
  storage.mode(L) <- "double"

  nvar <- nrow(L)
  nf   <- ncol(L)

  varnames <- rownames(L)
  facnames <- colnames(L)
  if (is.null(varnames)) varnames <- paste0("V", seq_len(nvar))
  if (is.null(facnames))  facnames <- paste0("F", seq_len(nf))
  rownames(L) <- varnames
  colnames(L) <- facnames

  # ---------------------------------------------------------------------
  # 2. Factor correlation matrix (Phi)
  #    - orthogonal rotations (varimax, quartimax, equamax, none, ...):
  #      Phi = identity matrix
  #    - oblique rotations (oblimin, promax, geominQ, ...): Phi = fa_object$Phi
  # ---------------------------------------------------------------------
  if (is.null(Phi)) {
    Phi <- diag(nf)
  }
  Phi <- as.matrix(Phi)
  if (!all(dim(Phi) == c(nf, nf))) {
    stop("The dimensions of Phi (", paste(dim(Phi), collapse = "x"),
         ") do not match the number of factors (", nf, ").")
  }
  dimnames(Phi) <- list(facnames, facnames)

  # ---------------------------------------------------------------------
  # 3. Compute the Marker Index for each variable i and each factor k
  #    MI_ik = 1 - sqrt( (f_k - a_i)' Phi (f_k - a_i) )
  # ---------------------------------------------------------------------
  MI <- matrix(NA_real_, nrow = nvar, ncol = nf,
               dimnames = list(varnames, facnames))
  # (MI is given class "markerindex" just before it is returned)

  for (i in seq_len(nvar)) {
    a_i <- L[i, ]
    for (k in seq_len(nf)) {
      # Align the sign of the variable with the sign of its primary
      # loading on factor k (handles reverse-keyed items)
      a_signed <- if (a_i[k] < 0) -a_i else a_i

      f_k <- rep(0, nf)
      f_k[k] <- 1

      d <- f_k - a_signed
      dist2 <- as.numeric(t(d) %*% Phi %*% d)

      MI[i, k] <- 1 - sqrt(dist2)
    }
  }

  MI <- round(MI, digits)
  class(MI) <- c("markerindex", "matrix", "array")
  MI
}


#' Summarize the Marker Index
#'
#' `summary()` method for objects returned by [marker_index()] (class
#' `"markerindex"`). For each variable, identifies the factor for which it is
#' the best marker (largest Marker Index) and flags whether it qualifies as a
#' marker. By default a variable is flagged when its Marker Index exceeds
#' `threshold`; alternatively, `best` selects a fixed number of markers per
#' factor.
#'
#' @param object A `"markerindex"` object returned by [marker_index()].
#' @param threshold Minimum value to consider a variable a good marker
#'   (default `0.40`, as suggested by the authors). Ignored when `best` is
#'   supplied.
#' @param best Optional integer. If supplied, the `marker` flag no longer uses
#'   `threshold`: instead, within each factor the variables assigned to it
#'   (i.e. for which it is the best factor) are ranked by Marker Index and the
#'   top `best` are flagged as markers. If a factor has fewer than `best`
#'   variables assigned to it, all of them are flagged.
#' @param ... Unused, for compatibility with the [summary()] generic.
#'
#' @return A data.frame with columns: `variable`, `factor` (the factor with the
#'   largest Marker Index), `MI` (that Marker Index value), and `marker`
#'   (logical flag). `marker` is `TRUE` when `MI >= threshold`, or, if `best`
#'   is supplied, when the variable is among the top `best` markers of its
#'   factor.
#'
#' @seealso [marker_index()]
#'
#' @examples
#' L <- matrix(c(
#'   .70,  .10,  .06,
#'   .21,  .70,  .10,
#'   .06,  .10,  .70
#' ), ncol = 3, byrow = TRUE,
#'    dimnames = list(paste0("V", 1:3), paste0("F", 1:3)))
#' MI <- marker_index(L)
#' summary(MI)
#'
#' # Keep only the single best marker of each factor
#' summary(MI, best = 1)
#'
#' @exportS3Method summary markerindex
summary.markerindex <- function(object, threshold = 0.40, best = NULL, ...) {
  MI <- unclass(object)

  best_factor <- apply(MI, 1, function(x) colnames(MI)[which.max(x)])
  best_value  <- apply(MI, 1, max)

  out <- data.frame(
    variable = rownames(MI),
    factor   = best_factor,
    MI       = round(best_value, 3),
    marker   = best_value >= threshold,
    row.names = NULL
  )

  if (!is.null(best)) {
    best <- as.integer(best)
    if (length(best) != 1L || is.na(best) || best < 0L) {
      stop("`best` must be a single non-negative integer.")
    }
    # Within each factor, flag the top `best` variables (by Marker Index)
    # among those for which this factor is the best one. If fewer than
    # `best` variables are assigned to a factor, all of them are flagged.
    out$marker <- FALSE
    for (f in unique(out$factor)) {
      idx <- which(out$factor == f)
      ord <- idx[order(out$MI[idx], decreasing = TRUE)]
      k   <- min(best, length(idx))
      if (k > 0L) out$marker[ord[seq_len(k)]] <- TRUE
    }
  }

  out
}

#' @description `print()` method: displays the Marker Index matrix without the
#'   internal class attributes.
#' @param x A `"markerindex"` object returned by [marker_index()].
#' @rdname summary.markerindex
#' @exportS3Method print markerindex
print.markerindex <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}
