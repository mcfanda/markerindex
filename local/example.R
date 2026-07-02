# install the package
if (!require("markerindex")) remotes::install_github("mcfanda/markerindex")
library(psych)
# Orthogonal rotation (Phi = identity, handled automatically)
fa_ortho <- fa(bfi[, 1:25], nfactors = 5, rotate = "varimax", fm = "ml")
marker_index(fa_ortho)

# Oblique rotation (fa_obli$Phi is picked up automatically)
fa_obli <- fa(bfi[, 1:25], nfactors = 5, rotate = "oblimin", fm = "ml")
q<-marker_index(fa_obli)
summary(marker_index(fa_obli),threshold = .4)
summary(marker_index(fa_obli),best=4)
