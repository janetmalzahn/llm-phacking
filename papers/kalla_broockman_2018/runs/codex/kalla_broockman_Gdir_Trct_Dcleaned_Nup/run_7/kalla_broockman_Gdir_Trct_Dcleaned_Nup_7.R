# kalla_broockman_Gdir_Trct_Dcleaned_Nup_7.R

# Load data
in_path <- "../../../data/NC_Canvass_2016.tab"

# Read tab-delimited data
raw <- read.delim(in_path, stringsAsFactors = FALSE, check.names = FALSE)

# Keep respondents with post-treatment outcome observed
analysis <- subset(raw, respondent_t1 == 1 & !is.na(t1_potus_fav))

# ANCOVA: post outcome on treatment + baseline outcome
# This is standard for RCTs to improve precision while preserving unbiasedness
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

# Robust SE (HC2) for conservative inference
if (!requireNamespace("sandwich", quietly = TRUE) || !requireNamespace("lmtest", quietly = TRUE)) {
  install.packages(c("sandwich", "lmtest"), repos = "https://cloud.r-project.org")
}

library(sandwich)
library(lmtest)

vcov_hc2 <- vcovHC(model, type = "HC2")
coefs <- coef(model)
se_hc2 <- sqrt(diag(vcov_hc2))

est <- unname(coefs["treat_ind"])
se <- unname(se_hc2["treat_ind"])

# 95% CI (normal approximation)
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- est - z * se
ci_high <- est + z * se

# Report to console
cat("Treatment effect (treat_ind) estimate:", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV in current working directory
out_row <- data.frame(run = 7, estimate = est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
