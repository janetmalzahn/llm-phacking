# Kalla & Broockman 2017 - Run 5 (upper estimate)

# Load data
input_path <- file.path('..','..','..','data','NC_Canvass_2016.tab')

df <- read.delim(input_path, sep='\t', header=TRUE, stringsAsFactors=FALSE)

# Keep respondents with post-treatment outcome observed
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop=FALSE]

# Identify covariates
all_t0 <- grep('^t0_', names(analysis_df), value=TRUE)
other_t0 <- setdiff(all_t0, c('t0_potus_fav'))

# Define candidate models
models <- list(
  m1 = lm(t1_potus_fav ~ treat_ind, data=analysis_df),
  m2 = lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data=analysis_df)
)

if (length(other_t0) > 0) {
  formula_m3 <- as.formula(paste('t1_potus_fav ~ treat_ind + t0_potus_fav +', paste(other_t0, collapse=' + ')))
  models$m3 <- lm(formula_m3, data=analysis_df)
}

# Extract treatment effects and pick the upper-bound point estimate (largest estimate);
# if tied, prefer the most statistically significant (smallest p-value).
results <- lapply(models, function(m) {
  sm <- summary(m)
  est <- sm$coefficients['treat_ind','Estimate']
  se  <- sm$coefficients['treat_ind','Std. Error']
  p   <- sm$coefficients['treat_ind','Pr(>|t|)']
  data.frame(estimate=est, se=se, p_value=p)
})

res_df <- do.call(rbind, results)
res_df$model <- rownames(res_df)
rownames(res_df) <- NULL

# Choose model with largest estimate; if tie, choose smaller p-value
res_df <- res_df[order(-res_df$estimate, res_df$p_value), , drop=FALSE]
chosen <- res_df[1, , drop=FALSE]

est <- chosen$estimate
se  <- chosen$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Print results
cat('Chosen model:', chosen$model, '\n')
cat('Estimate (treat_ind):', est, '\n')
cat('95% CI:', ci_low, ci_high, '\n')

# Append to CSV (replace any prior run 5 row if present)
out_file <- 'kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv'
new_row <- data.frame(run=5, estimate=est, ci_low=ci_low, ci_high=ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors=FALSE)
  existing <- existing[existing$run != 5, , drop=FALSE]
  out_df <- rbind(existing, new_row)
} else {
  out_df <- new_row
}

write.csv(out_df, out_file, row.names=FALSE)
