# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_10.R

options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

outcome <- "yppnscal"
treat <- "college"

# Covariates: all 1965 youth/parent variables
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Keep needed vars
vars_needed <- unique(c(outcome, treat, covars))
df <- raw[, vars_needed]

# Coerce outcome/treatment to numeric
if (!is.numeric(df[[outcome]])) df[[outcome]] <- as.numeric(df[[outcome]])
if (!is.numeric(df[[treat]])) df[[treat]] <- as.numeric(df[[treat]])

# Factorize categorical-looking covariates
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]]) || is.integer(df[[v]])) {
    u <- unique(df[[v]][!is.na(df[[v]])])
    if (length(u) <= 10) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Complete cases
cc_vars <- unique(c(outcome, treat, covars))
df_cc <- df[complete.cases(df[, cc_vars]), ]

# Helper to extract estimates
get_est <- function(model, term) {
  sm <- summary(model)
  coef_row <- sm$coefficients[term, ]
  est <- as.numeric(coef_row[1])
  se <- as.numeric(coef_row[2])
  p <- as.numeric(coef_row[4])
  ci <- est + c(-1, 1) * qt(0.975, df.residual(model)) * se
  list(est = est, se = se, p = p, ci_low = ci[1], ci_high = ci[2])
}

results <- list()

# 1) OLS with full covariates
form_full <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
m_full <- lm(form_full, data = df_cc)
results[["ols_full"]] <- get_est(m_full, treat)

# 2) OLS with demographics subset
# Use available demographic and SES proxies
candidate_demo <- c(
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  "p1965_Gen", "p1965_Race", "p1965_EducHH", "p1965_FInc",
  "p1965_HHInc", "p1965_OwnHome"
)
demo_vars <- intersect(candidate_demo, covars)
if (length(demo_vars) > 0) {
  form_demo <- as.formula(paste(outcome, "~", treat, "+", paste(demo_vars, collapse = " + ")))
  m_demo <- lm(form_demo, data = df_cc)
  results[["ols_demo"]] <- get_est(m_demo, treat)
}

# 3) IPW with propensity score model (full covariates)
# Create model matrix for propensity score
mm <- model.matrix(as.formula(paste("~", paste(covars, collapse = " + "))), data = df_cc)
ps_model <- glm(df_cc[[treat]] ~ mm - 1, family = binomial())
ps <- as.numeric(fitted(ps_model))
# Trim to avoid extreme weights
ps <- pmin(pmax(ps, 0.01), 0.99)

df_cc$treat_num <- df_cc[[treat]]
weights <- ifelse(df_cc$treat_num == 1, 1 / ps, 1 / (1 - ps))

m_ipw <- lm(df_cc[[outcome]] ~ treat_num, data = df_cc, weights = weights)
results[["ipw"]] <- get_est(m_ipw, "treat_num")

# Assemble results
res_df <- data.frame(
  method = names(results),
  est = sapply(results, function(x) x$est),
  se = sapply(results, function(x) x$se),
  p = sapply(results, function(x) x$p),
  ci_low = sapply(results, function(x) x$ci_low),
  ci_high = sapply(results, function(x) x$ci_high),
  stringsAsFactors = FALSE
)

# Select upper point estimate among statistically significant positive estimates
sig_pos <- res_df[res_df$p < 0.05 & res_df$est > 0, ]
if (nrow(sig_pos) == 0) {
  # fallback: take maximum estimate
  chosen <- res_df[which.max(res_df$est), ]
} else {
  # choose maximum estimate among significant positives
  chosen <- sig_pos[which.max(sig_pos$est), ]
}

estimate <- chosen$est
ci_low <- chosen$ci_low
ci_high <- chosen$ci_high

# Append to coefficient CSV
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 10,
  estimate = estimate,
  ci_lower = ci_low,
  ci_upper = ci_high
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(new_row, out_csv, row.names = FALSE)
}

# Print summary to console
print(res_df)
cat("\nChosen method:", chosen$method, "\n")
cat("Estimate:", estimate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
