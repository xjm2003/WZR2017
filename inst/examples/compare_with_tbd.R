# Cross-check against `tbd`, the reference implementation on CRAN by
# Shao, Liu, Wang and Zhou (the authors of the original paper).
#
#   install.packages("tbd")

library(WZR2017)
set.seed(1)

sim <- makedata(1000, delta1 = 1, delta2 = 1)

mine <- PROP_ER(sim)$sace
ref  <- tbd::sace(sim$Z, sim$S, sim$Y, sim$X, sim$A)$sace

cat("WZR2017::PROP_ER :", mine, "\n")
cat("tbd::sace        :", ref,  "\n")
cat("difference       :", mine - ref, "\n")
