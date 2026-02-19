# AIPW estimation of ATE for college on political participation

# Load data
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(in_path)) {
  stop("Input data file not found: ", in_path)
}

df <- read.csv(in_path, stringsAsFactors = FALSE)

# Identify outcome and treatment
outcome <- "yppnscal"
treat <- "college"

if (!(outcome %in% names(df))) stop("Outcome not found: ", outcome)
if (!(treat %in% names(df))) stop("Treatment not found: ", treat)

# Identify covariates (all 1965 youth and parent variables)
covars <- names(df)[grepl("^y1965_", names(df)) | grepl("^p1965_", names(df))]

# Keep complete cases on outcome, treatment, and covariates
vars_needed <- c(outcome, treat, covars)

# Convert treatment to binary numeric 0/1
# If already numeric but not 0/1, coerce to 0/1 based on unique values

df_sub <- df[, vars_needed]

# Drop rows with missing outcome or treatment
cc <- complete.cases(df_sub[, c(outcome, treat)])
df_sub <- df_sub[cc, , drop = FALSE]

# Helper: convert likely categorical numeric to factor
is_cat_numeric <- function(x) {
  if (!is.numeric(x)) return(FALSE)
  ux <- unique(x[!is.na(x)])
  length(ux) <= 10
}

for (v in covars) {
  if (v %in% names(df_sub)) {
    if (is.character(df_sub[[v]])) {
      df_sub[[v]] <- as.factor(df_sub[[v]])
    } else if (is_cat_numeric(df_sub[[v]])) {
      df_sub[[v]] <- as.factor(df_sub[[v]])
    }
  }
}

# Treatment handling
if (is.character(df_sub[[treat]]) || is.factor(df_sub[[treat]])) {
  df_sub[[treat]] <- as.numeric(as.factor(df_sub[[treat]]))
}

# Normalize treatment to 0/1
u_t <- sort(unique(df_sub[[treat]]))
if (length(u_t) != 2) stop("Treatment must be binary after coercion")
# Map the smaller value to 0, larger to 1
if (!all(u_t %in% c(0,1))) {
  df_sub[[treat]] <- ifelse(df_sub[[treat]] == u_t[2], 1, 0)
}

df_sub[[treat]] <- as.numeric(df_sub[[treat]])

# Remove rows with missing covariates for modeling
cc2 <- complete.cases(df_sub)
df_sub <- df_sub[cc2, , drop = FALSE]

# Build formulas
covar_formula <- paste(covars, collapse = " + ")
ps_formula <- as.formula(paste(treat, "~", covar_formula))
y_formula <- as.formula(paste(outcome, "~", treat, "+", covar_formula))

# Propensity score model
ps_fit <- suppressWarnings(glm(ps_formula, data = df_sub, family = binomial()))
ps <- as.numeric(predict(ps_fit, type = "response"))
# Stabilize ps
ps <- pmin(pmax(ps, 0.01), 0.99)

# Outcome model
y_fit <- lm(y_formula, data = df_sub)

# Predicted outcomes under treatment and control
new1 <- df_sub
new1[[treat]] <- 1
new0 <- df_sub
new0[[treat]] <- 0

mu1 <- as.numeric(predict(y_fit, newdata = new1))
mu0 <- as.numeric(predict(y_fit, newdata = new0))

Y <- df_sub[[outcome]]
Tt <- df_sub[[treat]]

# AIPW estimator
muhat <- ifelse(Tt == 1, mu1, mu0)
ate <- mean(mu1 - mu0 + (Tt - ps) / (ps * (1 - ps)) * (Y - muhat))

# Influence function for SE
phi <- (mu1 - mu0) + (Tt - ps) / (ps * (1 - ps)) * (Y - muhat) - ate
se <- sd(phi) / sqrt(length(phi))
ci_low <- ate - 1.96 * se
ci_high <- ate + 1.96 * se

# Report
cat("ATE (AIPW):", ate, "\n")
cat("SE:", se, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run_id = 3, estimate = ate, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
