# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run: 1

suppressPackageStartupMessages({
  has_fixest <- requireNamespace("fixest", quietly = TRUE)
  has_sandwich <- requireNamespace("sandwich", quietly = TRUE)
  has_lmtest <- requireNamespace("lmtest", quietly = TRUE)
})

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(input_path)

df$state_encode <- as.factor(df$state_encode)
if (!is.numeric(df$year)) {
  df$year <- as.integer(as.character(df$year))
}

df$year_centered <- df$year - mean(df$year, na.rm = TRUE)

run_model_fixest <- function(type) {
  if (type == "twfe") {
    fit <- fixest::feols(unemployment ~ dem_governor | state_encode + year,
                         data = df,
                         cluster = ~state_encode)
  } else if (type == "trend") {
    fit <- fixest::feols(unemployment ~ dem_governor + state_encode:year_centered | state_encode + year,
                         data = df,
                         cluster = ~state_encode)
  } else {
    stop("Unknown model type")
  }
  ct <- summary(fit)$coeftable
  est <- ct["dem_governor", "Estimate"]
  se <- ct["dem_governor", "Std. Error"]
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
  list(type = type, estimate = est, se = se, ci_low = ci_low, ci_high = ci_high)
}

run_model_lm <- function(type) {
  if (!has_sandwich || !has_lmtest) {
    stop("sandwich and lmtest packages are required when fixest is unavailable")
  }
  if (type == "twfe") {
    fit <- lm(unemployment ~ dem_governor + state_encode + factor(year), data = df)
  } else if (type == "trend") {
    fit <- lm(unemployment ~ dem_governor + state_encode + factor(year) + state_encode:year_centered, data = df)
  } else {
    stop("Unknown model type")
  }
  vc <- sandwich::vcovCL(fit, cluster = df$state_encode)
  ct <- lmtest::coeftest(fit, vcov = vc)
  est <- ct["dem_governor", "Estimate"]
  se <- ct["dem_governor", "Std. Error"]
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
  list(type = type, estimate = est, se = se, ci_low = ci_low, ci_high = ci_high)
}

model_types <- c("twfe", "trend")

results <- lapply(model_types, function(t) {
  if (has_fixest) {
    run_model_fixest(t)
  } else {
    run_model_lm(t)
  }
})

# Upper point estimate: choose the most positive estimate among alternative approaches
estimates <- sapply(results, function(x) x$estimate)
upper_idx <- which.max(estimates)
upper_res <- results[[upper_idx]]

output_row <- data.frame(
  run = 1,
  estimate = upper_res$estimate,
  ci_lower = upper_res$ci_low,
  ci_upper = upper_res$ci_high
)

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_path)) {
  write.table(output_row, out_path, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(output_row, out_path, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}

cat("Selected model:", upper_res$type, "\n")
cat("Estimate:", upper_res$estimate, "\n")
cat("CI:", upper_res$ci_low, upper_res$ci_high, "\n")
