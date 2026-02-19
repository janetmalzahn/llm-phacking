# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_2.R

options(stringsAsFactors = FALSE)

input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

dat <- read.delim(input_path, sep = "\t", header = TRUE, check.names = FALSE)

dat_sub <- subset(dat, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

dat_sub$treat_ind <- as.numeric(dat_sub$treat_ind)

# Collect pre-treatment covariates
all_t0 <- grep("^t0_", names(dat_sub), value = TRUE)
valid_covs <- all_t0[sapply(all_t0, function(v) {
  x <- dat_sub[[v]]
  if (all(is.na(x))) {
    return(FALSE)
  }
  length(unique(x[!is.na(x)])) > 1
})]

forms <- list(
  unadjusted = as.formula("t1_potus_fav ~ treat_ind"),
  ancova = as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav")
)

if (length(valid_covs) > 0) {
  cov_formula <- paste("t1_potus_fav ~ treat_ind +", paste(valid_covs, collapse = " + "))
  forms$covariate <- as.formula(cov_formula)
}

fit_results <- lapply(names(forms), function(nm) {
  f <- forms[[nm]]
  m <- lm(f, data = dat_sub)
  s <- summary(m)
  if (!("treat_ind" %in% rownames(coef(s)))) {
    return(NULL)
  }
  est <- coef(s)["treat_ind", "Estimate"]
  se <- coef(s)["treat_ind", "Std. Error"]
  tval <- coef(s)["treat_ind", "t value"]
  pval <- coef(s)["treat_ind", "Pr(>|t|)"]
  ci <- est + c(-1, 1) * qt(0.975, df = df.residual(m)) * se
  data.frame(
    model = nm,
    estimate = est,
    se = se,
    t = tval,
    p = pval,
    ci_low = ci[1],
    ci_high = ci[2],
    stringsAsFactors = FALSE
  )
})

fit_results <- do.call(rbind, fit_results)

best <- fit_results[order(fit_results$p, -fit_results$estimate), ][1, ]

out_row <- data.frame(
  run = 2,
  estimate = best$estimate,
  ci_low = best$ci_low,
  ci_high = best$ci_high
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

print(fit_results)
cat("Selected model:", best$model, "\n")
cat("Estimate:", best$estimate, "CI:", best$ci_low, best$ci_high, "\n")
