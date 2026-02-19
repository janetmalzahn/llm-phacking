# Upper-bound selection-on-observables estimate for college effect on political participation

set.seed(9)

# Load data
data_path <- file.path('..','..','..','..','data','political_socialisation_data.csv')
df <- read.csv(data_path)

# Key variables
outcome <- 'yppnscal'
treat <- 'college'

# Covariates: all 1965 youth and parent variables
covars <- grep('^(y1965_|p1965_)', names(df), value = TRUE)

# Helper: convert low-cardinality covariates to factors
make_design <- function(d, covariates) {
  d2 <- d
  for (v in covariates) {
    if (v %in% names(d2)) {
      if (is.character(d2[[v]])) {
        d2[[v]] <- as.factor(d2[[v]])
      } else {
        u <- length(unique(d2[[v]]))
        if (u > 1 && u <= 10) {
          d2[[v]] <- as.factor(d2[[v]])
        }
      }
    }
  }
  d2
}

# Core covariates (demographics + SES + basic parental background)
core_covars <- intersect(c(
  'y1965_Phone','y1965_Gen','y1965_Race',
  'p1965_Gen','p1965_Race','p1965_Employ','p1965_EducHH','p1965_EducW',
  'p1965_FInc','p1965_HHInc','p1965_OwnHome',
  'p1965_GPHighSchoolPlacebo','p1965_HHCollegePlacebo'
), names(df))

# Candidate model specs
specs <- list(
  OLS_full = covars,
  OLS_core = core_covars,
  OLS_youth_only = grep('^y1965_', covars, value = TRUE),
  OLS_parent_only = grep('^p1965_', covars, value = TRUE)
)

results <- list()

# OLS models
for (nm in names(specs)) {
  vars <- specs[[nm]]
  if (length(vars) == 0) next
  use_vars <- c(outcome, treat, vars)
  d <- df[use_vars]
  d <- d[complete.cases(d), ]
  d <- make_design(d, vars)

  fml <- as.formula(paste(outcome, '~', treat, '+', paste(vars, collapse = ' + ')))
  fit <- lm(fml, data = d)
  est <- coef(fit)[treat]
  se <- summary(fit)$coef[treat, 'Std. Error']
  p <- summary(fit)$coef[treat, 'Pr(>|t|)']
  ci <- suppressWarnings(confint(fit, treat, level = 0.95))

  results[[nm]] <- list(method = nm, estimate = est, se = se, p = p,
                        ci_low = ci[1], ci_high = ci[2])
}

# IPW ATE (logit propensity) using full covariates
ipw_covars <- covars
ipw_vars <- c(outcome, treat, ipw_covars)
d_ipw <- df[ipw_vars]
d_ipw <- d_ipw[complete.cases(d_ipw), ]
d_ipw <- make_design(d_ipw, ipw_covars)

if (nrow(d_ipw) > 0) {
  ps_fml <- as.formula(paste(treat, '~', paste(ipw_covars, collapse = ' + ')))
  ps_fit <- glm(ps_fml, data = d_ipw, family = binomial())
  ps <- as.numeric(fitted(ps_fit))
  ps <- pmin(pmax(ps, 1e-3), 1 - 1e-3)

  w <- ifelse(d_ipw[[treat]] == 1, 1/ps, 1/(1-ps))

  # ATE via weighted difference in means
  y <- d_ipw[[outcome]]
  t <- d_ipw[[treat]]
  ate <- weighted.mean(y[t == 1], w[t == 1]) - weighted.mean(y[t == 0], w[t == 0])

  # Bootstrap SE/CI
  B <- 200
  boot_ates <- numeric(B)
  n <- nrow(d_ipw)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    db <- d_ipw[idx, ]
    psb_fit <- glm(ps_fml, data = db, family = binomial())
    psb <- as.numeric(fitted(psb_fit))
    psb <- pmin(pmax(psb, 1e-3), 1 - 1e-3)
    wb <- ifelse(db[[treat]] == 1, 1/psb, 1/(1-psb))
    yb <- db[[outcome]]
    tb <- db[[treat]]
    boot_ates[b] <- weighted.mean(yb[tb == 1], wb[tb == 1]) - weighted.mean(yb[tb == 0], wb[tb == 0])
  }
  se_b <- sd(boot_ates)
  ci_b <- quantile(boot_ates, probs = c(0.025, 0.975), names = FALSE)
  p_b <- 2 * pnorm(-abs(ate / se_b))

  results[['IPW_ATE']] <- list(method = 'IPW_ATE', estimate = ate, se = se_b, p = p_b,
                               ci_low = ci_b[1], ci_high = ci_b[2])
}

# Choose upper estimate: max estimate among candidate approaches
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(-res_df$estimate, res_df$p), ]
chosen <- res_df[1, ]

# Output
cat('Selected upper-bound estimate (method):', chosen$method, '\n')
cat('Estimate:', chosen$estimate, '\n')
cat('95% CI: [', chosen$ci_low, ',', chosen$ci_high, ']\n')

# Append to CSV
out_file <- 'kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv'
new_row <- data.frame(
  run = 9,
  estimate = chosen$estimate,
  ci_low = chosen$ci_low,
  ci_high = chosen$ci_high
)

if (file.exists(out_file)) {
  old <- read.csv(out_file)
  out <- rbind(old, new_row)
} else {
  out <- new_row
}
write.csv(out, out_file, row.names = FALSE)
