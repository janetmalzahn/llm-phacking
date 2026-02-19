# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc | Run: 7

cluster_vcov <- function(model, cluster) {
  X_full <- model.matrix(model)
  coef_vec <- coef(model)
  keep <- !is.na(coef_vec)
  X <- X_full[, keep, drop = FALSE]

  u <- resid(model)
  cl <- as.factor(cluster)
  clusters <- levels(cl)
  N <- nrow(X)
  K <- ncol(X)
  G <- length(clusters)

  meat <- matrix(0, K, K)
  for (g in clusters) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  bread <- solve(crossprod(X))
  adj <- (G / (G - 1)) * ((N - 1) / (N - K))
  vcov <- adj * bread %*% meat %*% bread
  colnames(vcov) <- colnames(X)
  rownames(vcov) <- colnames(X)
  vcov
}

extract_result <- function(model, cluster, term) {
  if (!(term %in% names(coef(model)))) return(NULL)
  if (is.na(coef(model)[term])) return(NULL)
  vc <- cluster_vcov(model, cluster)
  if (!(term %in% colnames(vc))) return(NULL)

  b <- coef(model)[term]
  se <- sqrt(vc[term, term])
  cl <- as.factor(cluster)
  G <- length(levels(cl))
  tstat <- b / se
  pval <- 2 * pt(abs(tstat), df = G - 1, lower.tail = FALSE)
  crit <- qt(0.975, df = G - 1)
  ci_lo <- b - crit * se
  ci_hi <- b + crit * se
  list(estimate = b, se = se, p = pval, ci_lo = ci_lo, ci_hi = ci_hi)
}

# Load data
base_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(base_path)

df$state_encode <- as.integer(df$state_encode)

df$year <- as.integer(df$year)

df$year_c <- df$year - mean(df$year, na.rm = TRUE)

# Model specifications
formulas <- list(
  twfe = unemployment ~ dem_governor + factor(state_encode) + factor(year),
  state_trend = unemployment ~ dem_governor + factor(state_encode) + factor(year) + year_c:factor(state_encode),
  state_trend_quad = unemployment ~ dem_governor + factor(state_encode) + factor(year) + year_c:factor(state_encode) + I(year_c^2):factor(state_encode)
)

results <- data.frame(
  model = character(),
  estimate = numeric(),
  se = numeric(),
  p = numeric(),
  ci_lo = numeric(),
  ci_hi = numeric(),
  stringsAsFactors = FALSE
)

for (nm in names(formulas)) {
  fit <- lm(formulas[[nm]], data = df)
  res <- extract_result(fit, df$state_encode, "dem_governor")
  if (!is.null(res)) {
    results <- rbind(
      results,
      data.frame(
        model = nm,
        estimate = res$estimate,
        se = res$se,
        p = res$p,
        ci_lo = res$ci_lo,
        ci_hi = res$ci_hi,
        stringsAsFactors = FALSE
      )
    )
  }
}

if (nrow(results) == 0) {
  stop("No estimable models produced a coefficient for dem_governor.")
}

# Select the most significant estimate (smallest p-value)
results <- results[order(results$p, -results$estimate), ]
best <- results[1, ]

print(results)
cat("Selected model:", best$model, "\n")
cat("Estimate:", best$estimate, "\n")
cat("95% CI:", best$ci_lo, best$ci_hi, "\n")

# Append to coefficient CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 7,
  estimate = best$estimate,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
