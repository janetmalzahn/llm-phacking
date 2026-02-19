# kalla_broockman_Gques_Trct_Dcleaned_Nsig_10.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

library(estimatr)

# Load data
data_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
df <- read.delim(data_path, stringsAsFactors = FALSE)

# Restrict to respondents who completed the follow-up survey
df <- df[df$respondent_t1 == 1, ]

# Remove observations with missing outcome or treatment
df <- df[!is.na(df$t1_potus_fav) & !is.na(df$treat_ind), ]

# Estimate ATE using OLS with HC2 robust standard errors, clustering by household
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = df, clusters = hh_id, se_type = "CR2")

# Extract results
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("=== Results ===\n")
cat("ATE estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", summary(fit)$coefficients["treat_ind", "Pr(>|t|)"], "\n")
summary(fit)

# Append results to CSV
out_row <- data.frame(run = 10, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
out_file <- file.path("kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv")

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
