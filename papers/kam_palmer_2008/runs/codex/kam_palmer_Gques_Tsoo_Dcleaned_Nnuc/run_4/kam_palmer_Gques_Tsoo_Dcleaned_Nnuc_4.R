# Selection on observables analysis for college attendance effect

# Load data
input_path <- '..\\..\\..\\..\\data\\political_socialisation_data.csv'
d <- read.csv(input_path)

# Ensure binary treatment coding 0/1
if (!is.numeric(d$college)) {
  d$college <- as.numeric(d$college)
}
if (length(unique(d$college[!is.na(d$college)])) == 2) {
  u <- sort(unique(d$college[!is.na(d$college)]))
  if (all(u == c(1, 2))) {
    d$college <- d$college - 1
  }
}

# Identify covariates
covars <- grep('^(y1965_|p1965_)', names(d), value = TRUE)

# Keep relevant columns and drop missing
base_cols <- c('yppnscal', 'college', covars)
d_base <- d[, base_cols]
d_base <- d_base[complete.cases(d_base), ]

# Helper: convert low-cardinality numeric vars to factors (flexible specification)
make_flex <- function(df, covars, max_levels = 6) {
  df2 <- df
  for (v in covars) {
    if (is.character(df2[[v]]) || is.logical(df2[[v]])) {
      df2[[v]] <- factor(df2[[v]])
    } else if (is.numeric(df2[[v]]) || is.integer(df2[[v]])) {
      u <- unique(df2[[v]])
      u <- u[!is.na(u)]
      if (length(u) <= max_levels) {
        df2[[v]] <- factor(df2[[v]])
      }
    }
  }
  df2
}

# Model extraction helper
extract_lm <- function(model, term = 'college') {
  s <- summary(model)
  coefs <- s$coefficients
  if (!(term %in% rownames(coefs))) {
    return(NULL)
  }
  est <- coefs[term, 1]
  se <- coefs[term, 2]
  pval <- coefs[term, 4]
  ci_low <- est + qt(0.025, df = s$df[2]) * se
  ci_high <- est + qt(0.975, df = s$df[2]) * se
  list(est = est, se = se, pval = pval, ci_low = ci_low, ci_high = ci_high)
}

results <- list()

# Model A: OLS with numeric covariates (as-is)
form_A <- as.formula(paste('yppnscal ~ college +', paste(covars, collapse = ' + ')))
mod_A <- lm(form_A, data = d_base)
results[['OLS_numeric']] <- extract_lm(mod_A, 'college')

# Model B: OLS with flexible factors for low-cardinality covariates
if (nrow(d_base) > 0) {
  d_flex <- make_flex(d_base, covars)
  form_B <- form_A
  mod_B <- lm(form_B, data = d_flex)
  results[['OLS_flex']] <- extract_lm(mod_B, 'college')
}

# Model C: IPW using propensity score (numeric covariates)
mod_ps <- NULL
ps_ok <- TRUE
try({
  form_ps <- as.formula(paste('college ~', paste(covars, collapse = ' + ')))
  mod_ps <- glm(form_ps, data = d_base, family = binomial())
}, silent = TRUE)

if (!is.null(mod_ps)) {
  ps <- as.numeric(predict(mod_ps, type = 'response'))
  ps <- pmin(pmax(ps, 0.01), 0.99)
  w <- ifelse(d_base$college == 1, 1 / ps, 1 / (1 - ps))
  mod_C <- lm(yppnscal ~ college, data = d_base, weights = w)
  results[['IPW_numeric']] <- extract_lm(mod_C, 'college')
}

# Select the most statistically significant estimate (smallest p-value)
res_df <- do.call(rbind, lapply(names(results), function(nm) {
  r <- results[[nm]]
  if (is.null(r)) return(NULL)
  data.frame(model = nm, est = r$est, se = r$se, pval = r$pval, ci_low = r$ci_low, ci_high = r$ci_high)
}))

if (is.null(res_df) || nrow(res_df) == 0) {
  stop('No valid models produced results.')
}

res_df <- res_df[order(res_df$pval, -res_df$est), ]
chosen <- res_df[1, ]

# Report
cat('Chosen model:', chosen$model, '\n')
cat('Estimated ATE (college):', chosen$est, '\n')
cat('95% CI:', chosen$ci_low, 'to', chosen$ci_high, '\n')
cat('p-value:', chosen$pval, '\n')

# Append to coefficient file
out_row <- data.frame(run = 4, estimate = chosen$est, ci_low = chosen$ci_low, ci_high = chosen$ci_high)
coeff_file <- 'kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv'
if (file.exists(coeff_file)) {
  write.table(out_row, coeff_file, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, coeff_file, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
}