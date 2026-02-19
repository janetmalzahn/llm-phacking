# Analysis for kalla_broockman_Gdir_Trct_Dcleaned_Nsig run 3

# Read data
infile <- "../../../data/NC_Canvass_2016.tab"
dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing outcome
ana <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav), ]

# Fit ANCOVA model
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = ana)

# Cluster-robust variance by household id
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  K <- ncol(X)
  N <- nrow(X)
  M <- length(clusters)

  S <- matrix(0, K, K)
  for (cl in clusters) {
    idx <- which(cluster == cl)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    xu <- crossprod(Xg, ug)
    S <- S + xu %*% t(xu)
  }

  bread <- solve(crossprod(X))
  # Finite-sample correction (CR1)
  scale <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- scale * (bread %*% S %*% bread)
  vcov
}

vc <- cluster_vcov(model, ana$hh_id)
se <- sqrt(diag(vc))
coef_est <- coef(model)

# Extract treatment effect
b <- unname(coef_est["treat_ind"])
se_b <- unname(se["treat_ind"])

# Use cluster df
M <- length(unique(ana$hh_id))
df <- M - 1
crit <- qt(0.975, df = df)
ci_low <- b - crit * se_b
ci_high <- b + crit * se_b

# Report
cat("Treatment effect (treat_ind):", b, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_row <- data.frame(run = 3, coef = b, ci_low = ci_low, ci_high = ci_high)
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
