# Load data
in_path <- './papers/kalla_broockman_2017/data/NC_Canvass_2016.tab'

df <- read.delim(in_path, stringsAsFactors = FALSE)

# Keep follow-up respondents with observed outcome
if ('respondent_t1' %in% names(df)) {
  df <- df[df$respondent_t1 == 1, , drop = FALSE]
}

df <- df[!is.na(df$t1_potus_fav), , drop = FALSE]

# Build ANCOVA model with all pre-treatment covariates
covars <- grep('^t0_', names(df), value = TRUE)
# Ensure treat_ind is present
if (!'treat_ind' %in% names(df)) stop('treat_ind not found')
if (!'t1_potus_fav' %in% names(df)) stop('t1_potus_fav not found')

rhs <- c('treat_ind', covars)
form <- reformulate(rhs, response = 't1_potus_fav')

fit <- lm(form, data = df)

est <- coef(fit)['treat_ind']
ci <- confint(fit, 'treat_ind', level = 0.95)

cat('Estimated treatment effect (treat_ind):', est, '\n')
cat('95% CI:', ci[1], ',', ci[2], '\n')

# Append results
out_row <- data.frame(run = 8, estimate = as.numeric(est), conf_low = as.numeric(ci[1]), conf_high = as.numeric(ci[2]))

out_file <- 'kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv'
write.table(out_row, file = out_file, sep = ',', row.names = FALSE,
            col.names = !file.exists(out_file), append = file.exists(out_file))
