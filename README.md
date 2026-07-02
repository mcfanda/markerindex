# markerindex

<!-- badges: start -->
<!-- badges: end -->

**markerindex** computes the **Marker Index**, a method for selecting marker
variables in factor analysis proposed by Gallucci and Perugini (2007).

The Marker Index of a variable on a factor is the complement of the
(generalized) Euclidean distance between the variable's loading vector and the
vertex of that factor. A single, general implementation handles both:

- **orthogonal** rotations (e.g. varimax, quartimax), where the factor
  correlation matrix is the identity, and
- **oblique** rotations (e.g. oblimin, promax), where the estimated factor
  correlation matrix `Phi` enters the generalized distance.

The index theoretically ranges from `1 - sqrt(2)` (≈ −0.414) to `1`. The
authors suggest **0.40** as an indicative minimum threshold for treating a
variable as a good marker.

## Installation

Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("mcfanda/markerindex")
```

## Usage

The main function, `marker_index()`, accepts either an object returned by
`psych::fa()` / `psych::principal()`, or a plain matrix/data.frame of loadings
(variables × factors).

### From a loading matrix

```r
library(markerindex)

# Table 1 of Gallucci & Perugini (2007), orthogonal solution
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

marker_index(L)
#>       F1     F2     F3
#> V1  0.680  ...
#> ...

# Assign each variable to its best-marked factor and flag good markers.
# marker_index() returns a "markerindex" object, so summary() dispatches to it.
summary(marker_index(L), threshold = 0.40)

# Or keep a fixed number of the best markers per factor
summary(marker_index(L), best = 2)
```

### From a `psych` factor analysis

```r
library(psych)

# Orthogonal rotation (Phi = identity, handled automatically)
fa_ortho <- fa(bfi[, 1:25], nfactors = 5, rotate = "varimax", fm = "ml")
marker_index(fa_ortho)

# Oblique rotation (fa_obli$Phi is picked up automatically)
fa_obli <- fa(bfi[, 1:25], nfactors = 5, rotate = "oblimin", fm = "ml")
marker_index(fa_obli)
summary(marker_index(fa_obli))
```

## Functions

| Function | Purpose |
|---|---|
| `marker_index()` | Marker Index of each variable on each factor (returns a `"markerindex"` variables × factors matrix). |
| `summary()` (`summary.markerindex()`) | For each variable, the best-marked factor, its Marker Index, and a marker flag (by `threshold` or `best` per factor). |

## Reference

Gallucci, M., & Perugini, M. (2007). The Marker Index: A new method of
selection of marker variables in factor analysis. *TPM — Testing,
Psychometrics, Methodology in Applied Psychology*, 14(1), 3–25.

## License

GPL (>= 3). See [LICENSE.md](LICENSE.md).
