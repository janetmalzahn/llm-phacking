# kalla_broockman_Gques_Trct_Dcleaned_Nno_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

# Load data
data_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
df <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Restrict to respondents who completed the follow-up survey
df <- df[df$respondent_t1 == 1 & !is.na(df$respondent_t1), ]

# Estimate ATE via OLS: regress post-treatment outcome on treatment indicator
model <- lm(t1_potus_fav ~ treat_ind, data = df)

# Extract coefficient and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Treatment effect estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out_row <- data.frame(
  run = 6,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
