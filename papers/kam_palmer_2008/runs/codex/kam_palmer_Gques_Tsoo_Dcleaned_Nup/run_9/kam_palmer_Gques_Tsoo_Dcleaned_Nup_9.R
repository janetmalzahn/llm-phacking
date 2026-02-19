# Selection on observables analysis for college attendance and political participation

# Paths
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw_df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Key variables
outcome <- "yppnscal"
treat <- "college"

# Covariates: all pre-treatment variables from 1965
covars <- grep("^(y1965_|p1965_)", names(raw_df), value = TRUE)

# Drop composite indices that are linear combinations of component items
drop_covars <- c("y1965_Knowledge", "y1965_ClubLev", "p1965_Knowledge", "p1965_ClubLev")
covars <- setdiff(covars, drop_covars)

# Sanity checks
stopifnot(outcome %in% names(raw_df))
stopifnot(treat %in% names(raw_df))

# Build modeling data
model_df <- raw_df[, c(outcome, treat, covars)]

# Ensure treatment is numeric 0/1
if (is.factor(model_df[[treat]])) {
  lev <- levels(model_df[[treat]])
  if (all(lev %in% c("0", "1"))) {
    model_df[[treat]] <- as.numeric(as.character(model_df[[treat]]))
  } else if (all(tolower(lev) %in% c("no", "yes"))) {
    model_df[[treat]] <- ifelse(tolower(as.character(model_df[[treat]])) == "yes", 1, 0)
  } else {
    stop("Unexpected levels for treatment variable.")
  }
} else if (is.character(model_df[[treat]])) {
  if (all(unique(na.omit(model_df[[treat]])) %in% c("0", "1"))) {
    model_df[[treat]] <- as.numeric(model_df[[treat]])
  } else if (all(tolower(unique(na.omit(model_df[[treat]]))) %in% c("no", "yes"))) {
    model_df[[treat]] <- ifelse(tolower(model_df[[treat]]) == "yes", 1, 0)
  } else {
    stop("Unexpected values for treatment variable.")
  }
}

# Convert low-cardinality covariates to factors, keep others numeric
prep_covariate <- function(x) {
  if (is.character(x)) return(factor(x))
  if (is.factor(x)) return(x)
  if (is.numeric(x) || is.integer(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 6) return(factor(x))
  }
  return(x)
}

for (v in covars) {
  model_df[[v]] <- prep_covariate(model_df[[v]])
}

# Complete cases for outcome, treatment, and covariates
cc_idx <- complete.cases(model_df)
analysis_df <- model_df[cc_idx, ]

# Regression adjustment (selection on observables)
formula_str <- paste(outcome, "~", treat, "+", paste(covars, collapse = " + "))
model <- lm(as.formula(formula_str), data = analysis_df)

# HC2 robust standard errors
X <- model.matrix(model)
u <- resid(model)
h <- hatvalues(model)
w <- (u^2) / (1 - h)

bread <- qr.solve(crossprod(X), tol = 1e-12)
meat <- crossprod(X, X * w)
vcov_hc2 <- bread %*% meat %*% bread
se_hc2 <- sqrt(diag(vcov_hc2))

coef_vec <- coef(model)
idx <- which(names(coef_vec) == treat)
if (length(idx) != 1) stop("Treatment coefficient not found.")

est <- coef_vec[idx]
se <- se_hc2[idx]
ci <- est + c(-1, 1) * 1.96 * se

# Output results
out_row <- data.frame(run = 9, estimate = est, conf_low = ci[1], conf_high = ci[2])
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
}

# Print summary line
cat(sprintf("ATE (college -> yppnscal): %.4f\n", est))
cat(sprintf("95%% CI (HC2): [%.4f, %.4f]\n", ci[1], ci[2]))
cat(sprintf("N used: %d\n", nrow(analysis_df)))
