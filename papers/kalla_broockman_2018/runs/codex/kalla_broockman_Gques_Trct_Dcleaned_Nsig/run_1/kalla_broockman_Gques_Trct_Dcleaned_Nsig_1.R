# kalla_broockman_Gques_Trct_Dcleaned_Nsig_1.R
# Estimate ATE of pro-Democratic canvassing on post-treatment POTUS favorability

input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data
raw <- read.delim(input_path, stringsAsFactors = FALSE)

# Analysis sample: respondents with non-missing outcome
analysis <- subset(raw, respondent_t1 == 1 & !is.na(t1_potus_fav))

# ANCOVA model adjusting for baseline outcome for precision
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

# Extract treatment effect and 95% CI
est <- coef(model)["treat_ind"]
ci <- suppressMessages(confint(model, "treat_ind", level = 0.95))

# Prepare output row: 1, estimate, lower, upper
out_row <- data.frame(
  run = 1,
  estimate = as.numeric(est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

# Append to CSV (create if not exists)
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print summary and key estimate
cat("Treatment effect (treat_ind):", as.numeric(est), "\n")
cat("95% CI:", as.numeric(ci[1]), "to", as.numeric(ci[2]), "\n")