###############################################################################
# Thompson (2020) RDD Replication
# Effect of electing a Democratic sheriff on immigration detainer compliance
#
# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Clustering: election_id (mass points in running variable)
###############################################################################

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

cat("=== Data Summary ===\n")
cat("Observations:", nrow(df), "\n")
cat("Unique elections:", length(unique(df$election_id)), "\n")
cat("Outcome (share_detained_sheriff) - mean:", round(mean(df$share_detained_sheriff, na.rm = TRUE), 4),
    "sd:", round(sd(df$share_detained_sheriff, na.rm = TRUE), 4), "\n")
cat("Running var (vote_share) - mean:", round(mean(df$vote_share, na.rm = TRUE), 4),
    "range:", round(range(df$vote_share, na.rm = TRUE), 4), "\n")
cat("NAs in outcome:", sum(is.na(df$share_detained_sheriff)), "\n")
cat("NAs in running var:", sum(is.na(df$vote_share)), "\n\n")

# Drop any observations with missing values
df <- df[complete.cases(df[, c("vote_share", "share_detained_sheriff", "election_id")]), ]

###############################################################################
# Main RDD specification: rdrobust with MSE-optimal bandwidth, clustering
#
# - Triangular kernel (default, most common in applied RDD)
# - Local linear (p=1) is the standard default
# - Cluster on election_id due to mass points
# - Report robust bias-corrected confidence intervals (Calonico, Cattaneo, Titiunik 2014)
###############################################################################

cat("=== Main RDD: rdrobust, local linear, triangular kernel, clustered ===\n")
rd_main <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = df$election_id,
  all = TRUE
)
summary(rd_main)

# Extract the robust bias-corrected estimate and CI
# The coefficient is the conventional point estimate
# The CI uses robust bias-corrected inference (most credible)
coef_main <- rd_main$coef[1]  # Conventional point estimate
ci_lower  <- rd_main$ci[3, 1] # Robust CI lower
ci_upper  <- rd_main$ci[3, 2] # Robust CI upper

cat("\n=== Main Result ===\n")
cat("Coefficient (conventional):", round(coef_main, 6), "\n")
cat("Robust 95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("Robust p-value:", round(rd_main$pv[3], 6), "\n")
cat("Bandwidth (h):", round(rd_main$bws[1, 1], 4), "\n")
cat("Eff. obs (left/right):", rd_main$N_h[1], "/", rd_main$N_h[2], "\n\n")

###############################################################################
# Robustness checks (for diagnostics, not reported as main)
###############################################################################

# Local quadratic
cat("=== Robustness: Local quadratic (p=2) ===\n")
rd_p2 <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 2,
  kernel = "triangular",
  cluster = df$election_id,
  all = TRUE
)
summary(rd_p2)

# Uniform kernel
cat("=== Robustness: Uniform kernel ===\n")
rd_uniform <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 1,
  kernel = "uniform",
  cluster = df$election_id,
  all = TRUE
)
summary(rd_uniform)

# Half bandwidth
h_main <- rd_main$bws[1, 1]
cat("=== Robustness: Half bandwidth ===\n")
rd_half <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 1,
  h = h_main * 0.5,
  kernel = "triangular",
  cluster = df$election_id,
  all = TRUE
)
summary(rd_half)

# Double bandwidth
cat("=== Robustness: Double bandwidth ===\n")
rd_double <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 1,
  h = h_main * 2,
  kernel = "triangular",
  cluster = df$election_id,
  all = TRUE
)
summary(rd_double)

###############################################################################
# Output: Write main result to CSV
###############################################################################

out <- data.frame(
  run = 1,
  coefficient = coef_main,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\n=== Output written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv ===\n")
cat("Coefficient:", round(coef_main, 6), "\n")
cat("CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
