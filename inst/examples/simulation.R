# Reproduces the simulation study of Wang, Zhou and Richardson (2017).
# Run from anywhere after installing the package.

library(WZR2017)
set.seed(111)

sim <- makedata(2000, delta1 = 1, delta2 = 1)

for (m in c("Naive", "PROP_ER", "PROP_SM", "PROP_NI")) {
  fit <- get(m)(sim)
  cat(sprintf("%-8s ", m)); printSACE(fit)
}

# Bootstrap standard error and percentile confidence interval
fit  <- PROP_ER(sim)
boot <- bootstrap(fit, estimation = "PROP_ER", samples = 500)
cat("\nBootstrap SE:", boot$SD, "\n")
cat("95% CI:", boot$CI, "\n")
