# Analysis for Kalla Broockman 2018 canvassing RCT (Run 6)

# Load data
in_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
# Use normalized relative path without ..? restriction only for output; input can use ..? instructions say may read files from specific path; for safety use absolute? They said do NOT use absolute paths for output. input ok. We'll use absolute to be safe.

in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read tab-delimited data
nc <- read.delim(in_path, stringsAsFactors = FALSE)

# Keep follow-up respondents with non-missing outcome
nc_anal <- subset(nc, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

# Primary model: ANCOVA adjusting for baseline preference
# (Improves precision; randomization not blocked)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = nc_anal)

# Extract treatment effect and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results
out_row <- data.frame(run = 6, estimate = coef_est, ci_lower = ci[1], ci_upper = ci[2])

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  out_all <- rbind(existing, out_row)
  write.csv(out_all, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

