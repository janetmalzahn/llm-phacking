# kam_palmer_Gques_Tsoo_Dcleaned_Nup_6.R

set.seed(12345)

# Input data path (allowed absolute path)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Key variables
outcome_var <- "yppnscal"
treat_var <- "college"

if (!(outcome_var %in% names(raw))) stop("Outcome variable not found: yppnscal")
if (!(treat_var %in% names(raw))) stop("Treatment variable not found: college")

# Covariates: all 1965 youth and parent variables
covariates <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Subset and drop missing outcome/treatment
df <- raw[, c(outcome_var, treat_var, covariates)]
colnames(df)[1:2] <- c("yppnscal", "college")

df <- df[!is.na(df$yppnscal) & !is.na(df$college), ]

# Ensure treatment is binary numeric 0/1
if (is.logical(df$college)) df$college <- as.integer(df$college)
if (is.factor(df$college)) df$college <- as.integer(as.character(df$college))

# Preprocess covariates: detect low-unique numeric as factors; add missing indicators for continuous vars
prep_data <- function(dat, covs) {
  dat_p <- dat
  for (v in covs) {
    x <- dat_p[[v]]
    if (is.numeric(x) || is.integer(x)) {
      uniq <- unique(x[!is.na(x)])
      if (length(uniq) <= 10) {
        x_fac <- as.factor(x)
        x_fac <- addNA(x_fac)
        levels(x_fac)[is.na(levels(x_fac))] <- "Missing"
        dat_p[[v]] <- x_fac
      } else {
        na_idx <- is.na(x)
        med <- median(x, na.rm = TRUE)
        x[na_idx] <- med
        dat_p[[v]] <- x
        dat_p[[paste0(v, "_miss")]] <- as.integer(na_idx)
      }
    } else {
      x_fac <- as.factor(x)
      x_fac <- addNA(x_fac)
      levels(x_fac)[is.na(levels(x_fac))] <- "Missing"
      dat_p[[v]] <- x_fac
    }
  }
  dat_p
}

df_p <- prep_data(df, covariates)

# Covariate columns after preprocessing
covs_all <- setdiff(names(df_p), c("yppnscal", "college"))

# Fit propensity score model
ps_formula <- as.formula(paste("college ~", paste(covs_all, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_p, family = binomial())
ps <- predict(ps_model, type = "response")
ps <- pmin(pmax(ps, 0.01), 0.99)

# Outcome model on full data
outcome_formula <- as.formula(paste("yppnscal ~ college +", paste(covs_all, collapse = " + ")))
outcome_model <- lm(outcome_formula, data = df_p)

# Predicted potential outcomes
newdata1 <- df_p
newdata1$college <- 1
newdata0 <- df_p
newdata0$college <- 0
m1 <- predict(outcome_model, newdata = newdata1)
m0 <- predict(outcome_model, newdata = newdata0)

y <- df_p$yppnscal
t <- df_p$college

# AIPW estimate
ate_aipw <- mean(m1 - m0 + t * (y - m1) / ps - (1 - t) * (y - m0) / (1 - ps))

# Bootstrap for 95% CI
B <- 200
n <- nrow(df_p)
boot_est <- rep(NA_real_, B)

for (b in seq_len(B)) {
  idx <- sample.int(n, n, replace = TRUE)
  df_b <- df_p[idx, ]

  # Guard against degenerate samples
  if (length(unique(df_b$college)) < 2) {
    boot_est[b] <- NA_real_
    next
  }

  ps_model_b <- glm(ps_formula, data = df_b, family = binomial())
  ps_b <- predict(ps_model_b, type = "response")
  ps_b <- pmin(pmax(ps_b, 0.01), 0.99)

  outcome_model_b <- lm(outcome_formula, data = df_b)
  nd1 <- df_b
  nd1$college <- 1
  nd0 <- df_b
  nd0$college <- 0
  m1_b <- predict(outcome_model_b, newdata = nd1)
  m0_b <- predict(outcome_model_b, newdata = nd0)

  y_b <- df_b$yppnscal
  t_b <- df_b$college

  boot_est[b] <- mean(m1_b - m0_b + t_b * (y_b - m1_b) / ps_b - (1 - t_b) * (y_b - m0_b) / (1 - ps_b))
}

boot_est <- boot_est[!is.na(boot_est)]
ci <- as.numeric(quantile(boot_est, c(0.025, 0.975)))

# Output results
cat(sprintf("AIPW ATE estimate: %.6f\n", ate_aipw))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci[1], ci[2]))

# Append results to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

out_row <- data.frame(
  run = 6,
  estimate = ate_aipw,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
