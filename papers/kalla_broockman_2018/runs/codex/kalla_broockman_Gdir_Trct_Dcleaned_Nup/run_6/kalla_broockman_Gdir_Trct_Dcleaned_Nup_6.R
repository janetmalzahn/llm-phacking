# R script for kalla_broockman_Gdir_Trct_Dcleaned_Nup run 6
# Estimates ATE of persuasive canvassing on post-treatment presidential preference

# Load data
in_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")

dat <- read.delim(in_path, stringsAsFactors = FALSE)

# Restrict to respondents with post-treatment survey
analysis_dat <- dat[dat$respondent_t1 == 1, ]

# Primary model: ANCOVA with baseline outcome (pre-treatment preference)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_dat)

# Robust SEs if available
get_ci <- function(m) {
  alpha <- 0.05
  df <- m$df.residual
  est <- coef(m)["treat_ind"]

  if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
    vc <- sandwich::vcovHC(m, type = "HC2")
    se <- sqrt(diag(vc))["treat_ind"]
  } else {
    se <- summary(m)$coef["treat_ind", "Std. Error"]
  }

  tcrit <- qt(1 - alpha/2, df)
  ci_low <- est - tcrit * se
  ci_high <- est + tcrit * se

  list(est = est, low = ci_low, high = ci_high)
}

res <- get_ci(model)

# Output coefficient row
out_row <- data.frame(
  run = 6,
  estimate = res$est,
  ci_low = res$low,
  ci_high = res$high
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Also print result to console
print(out_row)
