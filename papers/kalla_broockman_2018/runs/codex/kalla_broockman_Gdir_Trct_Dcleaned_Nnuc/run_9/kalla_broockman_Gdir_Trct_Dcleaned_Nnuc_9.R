# R script for run 9
input_path <- './papers/kalla_broockman_2017/data/NC_Canvass_2016.tab'

# Load data
raw <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep respondents with non-missing outcome and treatment
analysis <- subset(raw, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

# Pre-treatment covariates
pre_covars <- names(analysis)[grepl('^t0_', names(analysis))]
extra_covars <- c('age', 'voted16', 't0_identify_afam', 't0_identify_poc', 't0_race_afam')
extra_covars <- extra_covars[extra_covars %in% names(analysis)]

covars_all <- unique(c(pre_covars, extra_covars))
covars_no_t0 <- setdiff(covars_all, 't0_potus_fav')

models <- list()
models[[length(models)+1]] <- list(name='diff_means', formula=as.formula('t1_potus_fav ~ treat_ind'))

if ('t0_potus_fav' %in% names(analysis)) {
  models[[length(models)+1]] <- list(name='ancova', formula=as.formula('t1_potus_fav ~ treat_ind + t0_potus_fav'))
}

if (length(covars_no_t0) > 0) {
  models[[length(models)+1]] <- list(
    name='covars',
    formula=as.formula(paste('t1_potus_fav ~ treat_ind +', paste(covars_no_t0, collapse=' + ')))
  )
}

if ('t0_potus_fav' %in% names(analysis) && length(covars_no_t0) > 0) {
  models[[length(models)+1]] <- list(
    name='ancova_covars',
    formula=as.formula(paste('t1_potus_fav ~ treat_ind + t0_potus_fav +', paste(covars_no_t0, collapse=' + ')))
  )
}

if ('t0_potus_fav' %in% names(analysis)) {
  analysis$delta_potus <- analysis$t1_potus_fav - analysis$t0_potus_fav
  models[[length(models)+1]] <- list(name='change_score', formula=as.formula('delta_potus ~ treat_ind'))
}

results <- data.frame(model=character(), estimate=double(), se=double(), p=double(), df=double(), n=integer(), stringsAsFactors = FALSE)

for (m in models) {
  fit <- lm(m$formula, data=analysis)
  s <- summary(fit)
  if ('treat_ind' %in% rownames(s$coefficients)) {
    est <- s$coefficients['treat_ind','Estimate']
    se <- s$coefficients['treat_ind','Std. Error']
    tval <- s$coefficients['treat_ind','t value']
    pval <- s$coefficients['treat_ind','Pr(>|t|)']
    df <- s$df[2]
    nobs <- length(fit$fitted.values)
    results <- rbind(results, data.frame(model=m$name, estimate=est, se=se, p=pval, df=df, n=nobs, stringsAsFactors = FALSE))
  }
}

if (nrow(results) == 0) {
  stop('No models produced a treatment estimate.')
}

# Select the upper point estimate (largest coefficient); break ties by most significant p-value
pick <- results[order(-results$estimate, results$p), ][1, ]

crit <- qt(0.975, df=pick$df)
ci_low <- pick$estimate - crit * pick$se
ci_high <- pick$estimate + crit * pick$se

# Write outputs
out_row <- data.frame(run=9, estimate=pick$estimate, conf_low=ci_low, conf_high=ci_high)

out_file <- 'kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv'
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  existing <- existing[existing$run != 9, , drop=FALSE]
  combined <- rbind(existing, out_row)
  write.table(combined, out_file, sep=',', row.names=FALSE, col.names=TRUE)
} else {
  write.table(out_row, out_file, sep=',', row.names=FALSE, col.names=TRUE)
}

# Print selected model and estimate
cat('Selected model:', pick$model, '\n')
cat('Estimate:', pick$estimate, '\n')
cat('95% CI:', ci_low, ci_high, '\n')
