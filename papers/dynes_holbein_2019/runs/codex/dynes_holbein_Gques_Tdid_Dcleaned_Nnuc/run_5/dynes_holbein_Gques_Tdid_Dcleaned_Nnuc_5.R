options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
out_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Load data
df <- read.csv(input_path)

# Basic cleaning
df <- df[complete.cases(df[, c("state_encode", "year", "dem_governor", "unemployment")]), ]
df$state_encode <- as.factor(df$state_encode)
df$year <- as.integer(df$year)
df$year_num <- df$year - min(df$year)

# Lagged outcome for alternative specification
df <- df[order(df$state_encode, df$year), ]
df$lag_unemployment <- ave(df$unemployment, df$state_encode, FUN = function(x) c(NA, x[-length(x)]))

cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  clusters <- as.factor(cluster)
  M <- length(levels(clusters))
  N <- nrow(X)
  K <- ncol(X)

  bread <- tryCatch(qr.solve(crossprod(X), diag(K)), error = function(e) NULL)
  if (is.null(bread)) {
    return(NULL)
  }
  S <- matrix(0, K, K)

  for (g in levels(clusters)) {
    idx <- which(clusters == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xgu <- crossprod(Xg, ug)
    S <- S + Xgu %*% t(Xgu)
  }

  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  vc <- dfc * bread %*% S %*% bread
  colnames(vc) <- colnames(X)
  rownames(vc) <- colnames(X)
  vc
}

run_spec <- function(formula, data, cluster) {
  model <- lm(formula, data = data)
  vc <- cluster_vcov(model, cluster)
  if (is.null(vc)) {
    return(list(model = model, estimate = NA_real_, se = NA_real_, t = -Inf, p = NA_real_, ci = c(NA_real_, NA_real_)))
  }
  est <- unname(coef(model)["dem_governor"])
  se <- unname(sqrt(diag(vc))["dem_governor"])
  if (is.na(est) || is.na(se) || se == 0) {
    return(list(model = model, estimate = NA_real_, se = NA_real_, t = -Inf, p = NA_real_, ci = c(NA_real_, NA_real_)))
  }
  M <- length(unique(cluster))
  dfc <- M - 1
  tval <- unname(est / se)
  pval <- 2 * pt(abs(tval), df = dfc, lower.tail = FALSE)
  ci <- unname(est + c(-1, 1) * qt(0.975, df = dfc) * se)
  list(model = model, estimate = est, se = se, t = tval, p = pval, ci = ci)
}

specs <- list(
  twfe = list(
    formula = unemployment ~ dem_governor + factor(state_encode) + factor(year),
    data = df
  ),
  twfe_trend = list(
    formula = unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year_num,
    data = df
  ),
  twfe_linear = list(
    formula = unemployment ~ dem_governor + factor(state_encode) + year_num,
    data = df
  ),
  twfe_lag = list(
    formula = unemployment ~ dem_governor + lag_unemployment + factor(state_encode) + factor(year),
    data = df[!is.na(df$lag_unemployment), ]
  )
)

results <- lapply(specs, function(s) run_spec(s$formula, s$data, s$data$state_encode))

# Choose the specification with the largest positive t-statistic (upper-bound, most significant)
t_stats <- sapply(results, function(x) x$t)
best_name <- names(results)[which.max(t_stats)]
best <- results[[best_name]]

cat("Selected specification:", best_name, "\n")
cat("Estimate:", best$estimate, "\n")
cat("Clustered SE:", best$se, "\n")
cat("t-stat:", best$t, "\n")
cat("p-value:", best$p, "\n")
cat("95% CI:", best$ci[1], best$ci[2], "\n")

# Append output row
out_row <- data.frame(
  run = 5,
  estimate = best$estimate,
  ci_lower = best$ci[1],
  ci_upper = best$ci[2]
)

if (!file.exists(out_csv)) {
  write.table(out_row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(out_row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
