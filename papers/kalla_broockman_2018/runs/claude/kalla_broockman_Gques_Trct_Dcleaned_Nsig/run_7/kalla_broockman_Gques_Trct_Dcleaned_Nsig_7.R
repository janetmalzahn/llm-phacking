# kalla_broockman_Gques_Trct_Dcleaned_Nsig_7.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

# Load data
data_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
df <- read.delim(data_path, stringsAsFactors = FALSE)

# Restrict to respondents who completed the follow-up survey
df <- df[df$respondent_t1 == 1 & !is.na(df$respondent_t1), ]

# Remove observations with missing outcome or treatment
df <- df[!is.na(df$t1_potus_fav) & !is.na(df$treat_ind), ]

# Estimate ATE using OLS with pre-treatment covariate for precision
# Covariate adjustment with baseline outcome is standard in RCTs (Lin 2013)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)

# Extract results
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("=== Results ===\n")
cat("ATE estimate (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Summary:\n")
print(summary(model))

# Append results to CSV
out_row <- data.frame(
  run = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results written to", csv_path, "\n")
