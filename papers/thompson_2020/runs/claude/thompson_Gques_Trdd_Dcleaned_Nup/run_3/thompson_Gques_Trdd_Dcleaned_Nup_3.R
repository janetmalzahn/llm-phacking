## Thompson (2020) RDD Replication — Run 3
## Effect of electing a Democratic sheriff on immigration detainer compliance
## RDD with rdrobust, clustering on election_id

library(rdrobust)

# ---------- Load data ----------
data_path <- file.path(
  "./papers/thompson_2020/data",
  "thompson_2020_clean_clear_data.csv"
)
df <- read.csv(data_path)

cat("Observations:", nrow(df), "\n")
cat("Unique elections:", length(unique(df$election_id)), "\n")
cat("Range of vote_share:", range(df$vote_share), "\n")
cat("Mean outcome:", mean(df$share_detained_sheriff, na.rm = TRUE), "\n\n")

# ---------- Main RDD specification ----------
# MSE-optimal bandwidth, local-linear (p=1), triangular kernel
# Cluster on election_id (mass points in running variable)
# Report robust bias-corrected inference (Calonico, Cattaneo, Titiunik 2014)

rd_main <- rdrobust(
  y      = df$share_detained_sheriff,
  x      = df$vote_share,
  c      = 0,
  p      = 1,
  kernel = "triangular",
  cluster = df$election_id,
  bwselect = "mserd",
  all     = TRUE
)

summary(rd_main)

# Extract the conventional estimate and robust bias-corrected CI
# The conventional coefficient is the primary point estimate
# The robust CI accounts for bias from local polynomial estimation
coef_est <- rd_main$coef["Conventional", ]
ci_lower <- rd_main$ci["Robust", "CI Lower"]
ci_upper <- rd_main$ci["Robust", "CI Upper"]

cat("\n--- Main Result ---\n")
cat("Conventional RD estimate:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd_main$bws["h", "left"], rd_main$bws["h", "right"], "\n")
cat("Effective N (left/right):", rd_main$N_h, "\n\n")

# ---------- Write output ----------
out <- data.frame(
  run        = 3,
  estimate   = as.numeric(coef_est),
  ci_lower   = as.numeric(ci_lower),
  ci_upper   = as.numeric(ci_upper)
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("Results written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
