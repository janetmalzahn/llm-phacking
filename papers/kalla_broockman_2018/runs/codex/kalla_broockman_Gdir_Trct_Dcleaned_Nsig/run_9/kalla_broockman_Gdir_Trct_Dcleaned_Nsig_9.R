# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_9.R

# Load data
input_path <- './papers/kalla_broockman_2017/data/NC_Canvass_2016.tab'
raw <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep follow-up respondents with observed outcome
analysis <- raw[raw$respondent_t1 == 1 & !is.na(raw$t1_potus_fav), ]

# Define covariates (pre-treatment)
pre_covars <- names(analysis)[grepl('^t0_', names(analysis))]
# Include age if present and not missing
if ('age' %in% names(analysis)) {
  pre_covars <- c(pre_covars, 'age')
}

# Build formula
rhs_terms <- c('treat_ind', pre_covars)
rhs_terms <- unique(rhs_terms)
form <- as.formula(paste('t1_potus_fav ~', paste(rhs_terms, collapse = ' + ')))

# Fit model
fit <- lm(form, data = analysis)

# Extract treatment effect and 95% CI
est <- unname(coef(fit)['treat_ind'])
ci <- confint(fit, 'treat_ind', level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report
cat('Treatment effect (treat_ind):', est, '\n')
cat('95% CI:', ci_low, ci_high, '\n')

# Append results
out_file <- 'kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv'
new_row <- data.frame(run = 9, estimate = est, conf_low = ci_low, conf_high = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  # Align columns if needed
  for (nm in names(new_row)) {
    if (!nm %in% names(existing)) existing[[nm]] <- NA
  }
  for (nm in names(existing)) {
    if (!nm %in% names(new_row)) new_row[[nm]] <- NA
  }
  existing <- existing[, names(new_row)]
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
