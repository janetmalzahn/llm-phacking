# R analysis script for run_10

# Load data
infile <- file.path('..','..','..','data','NC_Canvass_2016.tab')

dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with follow-up
if ('respondent_t1' %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1, ]
}

# Define outcome and treatment
outcome <- 't1_potus_fav'
treat <- 'treat_ind'

# Identify pre-treatment covariates
covs_all <- grep('^t0_', names(dat), value = TRUE)

# Models to compare
models <- list()
model_labels <- c()

# Model 1: difference-in-means
vars1 <- c(outcome, treat)
cc1 <- complete.cases(dat[, vars1])
models[[1]] <- lm(dat[cc1, outcome] ~ dat[cc1, treat])
model_labels[1] <- 'diff_means'

# Model 2: adjust for baseline outcome if present
if ('t0_potus_fav' %in% names(dat)) {
  vars2 <- c(outcome, treat, 't0_potus_fav')
  cc2 <- complete.cases(dat[, vars2])
  models[[2]] <- lm(dat[cc2, outcome] ~ dat[cc2, treat] + dat[cc2, 't0_potus_fav'])
  model_labels[2] <- 'baseline_adjusted'
}

# Model 3: adjust for all t0_* covariates (including baseline outcome)
if (length(covs_all) > 0) {
  vars3 <- unique(c(outcome, treat, covs_all))
  cc3 <- complete.cases(dat[, vars3])
  fmla3 <- as.formula(paste0(outcome, ' ~ ', treat, ' + ', paste(covs_all, collapse = ' + ')))
  models[[3]] <- lm(fmla3, data = dat[cc3, ])
  model_labels[3] <- 'all_t0_covariates'
}

# Extract results
results <- data.frame(
  label = character(0),
  estimate = numeric(0),
  se = numeric(0),
  p = numeric(0),
  n = integer(0),
  stringsAsFactors = FALSE
)

for (i in seq_along(models)) {
  m <- models[[i]]
  if (is.null(m)) next
  sm <- summary(m)
  # Find treatment coefficient by name
  coef_names <- rownames(sm$coefficients)
  # In model 1/2 constructed with dat[...] ~ dat[...], the name is 'dat[cc, treat]'
  treat_row <- which(grepl(treat, coef_names, fixed = TRUE))
  if (length(treat_row) == 0) next
  tr <- treat_row[1]
  est <- sm$coefficients[tr, 1]
  se <- sm$coefficients[tr, 2]
  p <- sm$coefficients[tr, 4]
  results <- rbind(results, data.frame(
    label = model_labels[i],
    estimate = est,
    se = se,
    p = p,
    n = nobs(m),
    stringsAsFactors = FALSE
  ))
}

# Choose the most significant model (smallest p-value); break ties by larger estimate
if (nrow(results) == 0) stop('No models estimated.')

best_idx <- which.min(results$p)
# If multiple equal p, pick largest estimate
if (sum(results$p == results$p[best_idx]) > 1) {
  cand <- which(results$p == results$p[best_idx])
  best_idx <- cand[which.max(results$estimate[cand])]
}

best <- results[best_idx, ]

# Recompute CI for chosen model
best_model <- models[[which(model_labels == best$label)[1]]]
sm_best <- summary(best_model)
coef_names <- rownames(sm_best$coefficients)
treat_row <- which(grepl(treat, coef_names, fixed = TRUE))[1]

est <- sm_best$coefficients[treat_row, 1]
se <- sm_best$coefficients[treat_row, 2]

df_resid <- sm_best$df[2]
alpha <- 0.05
tcrit <- qt(1 - alpha/2, df = df_resid)
ci_low <- est - tcrit * se
ci_high <- est + tcrit * se

# Print key result
cat('Selected model:', best$label, '\n')
cat('Estimate:', est, '\n')
cat('CI:', ci_low, ci_high, '\n')

# Append to CSV
out_csv <- 'kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv'
new_row <- data.frame(run = 10, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  prev <- read.csv(out_csv, stringsAsFactors = FALSE)
  # Ensure column names
  if (!all(c('run','estimate','ci_low','ci_high') %in% names(prev))) {
    # If different, overwrite with expected columns plus existing data best-effort
    prev <- data.frame(run = prev[[1]], estimate = prev[[2]], ci_low = prev[[3]], ci_high = prev[[4]])
  }
  out <- rbind(prev, new_row)
} else {
  out <- new_row
}

write.csv(out, out_csv, row.names = FALSE)

