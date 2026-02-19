# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nnuc run 9
# Upper point estimate: choose most statistically significant specification

options(stringsAsFactors = FALSE)

# Paths (relative output required)
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data
dat <- read.delim(input_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents who completed follow-up and non-missing outcome
dat <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav), , drop = FALSE]

# Helper to fit model and extract stats
get_model_stats <- function(formula, data) {
  # complete cases for variables in formula
  vars <- all.vars(formula)
  d <- data[complete.cases(data[, vars, drop = FALSE]), , drop = FALSE]
  if (nrow(d) < 5) return(NULL)
  fit <- lm(formula, data = d)
  # default SE
  coefs <- summary(fit)$coefficients
  if (!("treat_ind" %in% rownames(coefs))) return(NULL)
  est <- coefs["treat_ind", "Estimate"]
  se <- coefs["treat_ind", "Std. Error"]
  tval <- coefs["treat_ind", "t value"]
  pval <- coefs["treat_ind", "Pr(>|t|)"]
  df <- fit$df.residual

  list(
    formula = formula,
    n = nrow(d),
    est = est,
    se = se,
    t = tval,
    p = pval,
    df = df
  )
}

# Candidate specifications
specs <- list(
  t1_potus_fav ~ treat_ind,
  t1_potus_fav ~ treat_ind + t0_potus_fav
)

# Add specification with all t0_* covariates (if present)
t0_vars <- grep("^t0_", names(dat), value = TRUE)
# Avoid duplicate inclusion of outcome or identifiers in covariates
# Keep t0_potus_fav as a covariate if present
if (length(t0_vars) > 0) {
  covars <- t0_vars
  specs <- c(specs, list(as.formula(
    paste("t1_potus_fav ~ treat_ind +", paste(covars, collapse = " + "))
  )))
}

# Evaluate specs
results <- lapply(specs, get_model_stats, data = dat)
results <- Filter(Negate(is.null), results)

if (length(results) == 0) {
  stop("No valid models could be estimated.")
}

# Choose most statistically significant (smallest p-value); tie-breaker: larger estimate
pvals <- sapply(results, function(x) x$p)
min_p <- min(pvals, na.rm = TRUE)
idx <- which(pvals == min_p)
if (length(idx) > 1) {
  ests <- sapply(results[idx], function(x) x$est)
  idx <- idx[which.max(ests)]
} else {
  idx <- idx[1]
}

best <- results[[idx]]

# 95% CI using t critical
alpha <- 0.05
crit <- qt(1 - alpha/2, df = best$df)
ci_low <- best$est - crit * best$se
ci_high <- best$est + crit * best$se

# Report to console
cat("Selected specification:\n")
cat(deparse(best$formula), "\n")
cat(sprintf("N = %d\n", best$n))
cat(sprintf("Estimate (treat_ind) = %.6f\n", best$est))
cat(sprintf("SE = %.6f\n", best$se))
cat(sprintf("p-value = %.6f\n", best$p))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 9,
  estimate = best$est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_file)) {
  old <- read.csv(out_file, stringsAsFactors = FALSE)
  out <- rbind(old, new_row)
} else {
  out <- new_row
}

write.csv(out, out_file, row.names = FALSE)
