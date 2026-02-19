# -*- coding: ascii -*-
# Analysis for Kalla & Broockman canvassing RCT (Run 8)

# Load data
infile <- "..\\..\\..\\data\\NC_Canvass_2016.tab"
dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep follow-up respondents with non-missing outcome
analysis <- subset(dat, respondent_t1 == 1 & !is.na(t1_potus_fav))

# Build covariate list: all pre-treatment covariates starting with t0_
# Exclude t0_potus_fav from the prefix list to avoid duplication
covars <- setdiff(grep("^t0_", names(analysis), value = TRUE), "t0_potus_fav")

# Construct formula
rhs <- c("treat_ind", "t0_potus_fav", covars)
form <- as.formula(paste("t1_potus_fav ~", paste(rhs, collapse = " + ")))

# Fit OLS
model <- lm(form, data = analysis)

# Extract treatment effect and 95% CI
coef_est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

if (!file.exists(out_csv)) {
  write.table(
    data.frame(run = integer(), estimate = numeric(), ci_low = numeric(), ci_high = numeric()),
    out_csv,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

write.table(
  data.frame(run = 8, estimate = coef_est, ci_low = ci_low, ci_high = ci_high),
  out_csv,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
