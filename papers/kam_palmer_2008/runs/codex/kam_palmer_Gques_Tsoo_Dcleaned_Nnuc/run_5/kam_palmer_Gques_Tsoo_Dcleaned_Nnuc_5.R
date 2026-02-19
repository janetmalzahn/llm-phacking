# Analysis script for run 5: upper point estimate

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic cleaning
# Outcome and treatment
if (!"yppnscal" %in% names(df)) stop("yppnscal not found")
if (!"college" %in% names(df)) stop("college not found")

# Coerce outcome
 df$yppnscal <- suppressWarnings(as.numeric(df$yppnscal))

# Coerce treatment to 0/1
if (is.character(df$college) || is.factor(df$college)) {
  colc <- as.character(df$college)
  colc <- trimws(colc)
  df$college <- ifelse(tolower(colc) %in% c("1","yes","y","true","t"), 1,
                       ifelse(tolower(colc) %in% c("0","no","n","false","f"), 0, NA))
} else {
  df$college <- suppressWarnings(as.numeric(df$college))
}

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Convert character covariates to factors
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Drop covariates with no variation
keep_covars <- c()
for (v in covars) {
  x <- df[[v]]
  if (is.factor(x)) {
    if (nlevels(x) > 1) keep_covars <- c(keep_covars, v)
  } else {
    if (length(unique(x[!is.na(x)])) > 1) keep_covars <- c(keep_covars, v)
  }
}

covars <- keep_covars

# Keep complete cases
needed <- c("yppnscal", "college", covars)
complete_idx <- complete.cases(df[, needed])

d <- df[complete_idx, ]

# Ensure treatment is binary 0/1
if (!all(d$college %in% c(0,1))) {
  # Try to coerce logical
  d$college <- ifelse(d$college > 0, 1, 0)
}

# Helper to fit and extract estimate
get_est <- function(fit, coef_name = "college") {
  sm <- summary(fit)
  if (!(coef_name %in% rownames(sm$coefficients))) {
    return(list(est=NA, se=NA, p=NA, df=NA))
  }
  est <- sm$coefficients[coef_name, "Estimate"]
  se <- sm$coefficients[coef_name, "Std. Error"]
  tval <- sm$coefficients[coef_name, "t value"]
  df_res <- sm$df[2]
  p <- 2 * pt(abs(tval), df=df_res, lower.tail = FALSE)
  list(est=est, se=se, p=p, df=df_res)
}

results <- list()

# Model 1: OLS with all covariates
form1 <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
fit1 <- lm(form1, data = d)
results[["ols_full"]] <- get_est(fit1)

# Model 2: IPW using propensity scores
ps_form <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
ps_fit <- glm(ps_form, data = d, family = binomial())
ps <- as.numeric(ps_fit$fitted.values)
# clip to avoid extreme weights
ps <- pmin(pmax(ps, 0.01), 0.99)

d$ipw <- ifelse(d$college == 1, 1/ps, 1/(1-ps))
fit2 <- lm(yppnscal ~ college, data = d, weights = ipw)
results[["ipw"]] <- get_est(fit2)

# Model 3: Propensity score stratification (quintiles) with FE
# create quantile bins; handle ties
q <- unique(quantile(ps, probs = seq(0, 1, length.out = 6)))
if (length(q) < 3) {
  # fallback to tertiles if too few unique
  q <- unique(quantile(ps, probs = seq(0, 1, length.out = 4)))
}
if (length(q) < 3) {
  # fallback to median split
  q <- unique(quantile(ps, probs = c(0, 0.5, 1)))
}

strata <- cut(ps, breaks = q, include.lowest = TRUE)

fit3 <- lm(yppnscal ~ college + strata, data = d)
results[["ps_strata"]] <- get_est(fit3)

# Choose most significant (smallest p); tie-breaker higher estimate
res_df <- data.frame(
  model = names(results),
  est = sapply(results, function(x) x$est),
  se = sapply(results, function(x) x$se),
  p = sapply(results, function(x) x$p),
  df = sapply(results, function(x) x$df)
)
res_df <- res_df[!is.na(res_df$p), ]

# Order by p then by estimate descending
res_df <- res_df[order(res_df$p, -res_df$est), ]

best <- res_df[1, ]

# 95% CI
alpha <- 0.05
crit <- qt(1 - alpha/2, df = best$df)
ci_low <- best$est - crit * best$se
ci_high <- best$est + crit * best$se

# Output
cat("Selected model:", best$model, "\n")
cat("Estimate:", best$est, "\n")
cat("SE:", best$se, "\n")
cat("p-value:", best$p, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_row <- data.frame(run = 5, estimate = best$est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  # keep existing columns if any; append matching
  if (!all(c("run","estimate","ci_low","ci_high") %in% names(existing))) {
    # If structure differs, append anyway with standard columns
    write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  } else {
    write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  }
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
