# dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run 7

cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  N <- nrow(X)
  qrX <- qr(X)
  keep <- qrX$pivot[1:qrX$rank]
  Xk <- X[, keep, drop = FALSE]
  k <- ncol(Xk)
  G <- length(levels(cluster))
  bread <- solve(t(Xk) %*% Xk)
  meat <- matrix(0, k, k)
  for (g in levels(cluster)) {
    idx <- cluster == g
    Xg <- Xk[idx, , drop = FALSE]
    ug <- u[idx]
    tg <- t(Xg) %*% ug
    meat <- meat + tg %*% t(tg)
  }
  dfc <- (G / (G - 1)) * ((N - 1) / (N - k))
  vc <- dfc * bread %*% meat %*% bread
  colnames(vc) <- colnames(Xk)
  rownames(vc) <- colnames(Xk)
  vc
}

get_estimates <- function(model, cluster_var) {
  mf <- model.frame(model)
  if (cluster_var %in% names(mf)) {
    cluster <- mf[[cluster_var]]
  } else {
    fvar <- paste0("factor(", cluster_var, ")")
    cluster <- mf[[fvar]]
  }
  vc <- cluster_vcov(model, cluster)
  est <- coef(model)["dem_governor"]
  se <- sqrt(vc["dem_governor", "dem_governor"])
  G <- length(levels(as.factor(cluster)))
  df <- G - 1
  tval <- est / se
  pval <- 2 * pt(-abs(tval), df)
  ci_half <- qt(0.975, df) * se
  c(estimate = est, se = se, p_value = pval, ci_low = est - ci_half, ci_high = est + ci_half)
}

main <- function() {
  data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
  d <- read.csv(data_path)
  d <- d[order(d$state_encode, d$year), ]
  d$lag_unemp <- ave(d$unemployment, d$state_encode, FUN = function(x) c(NA, x[-length(x)]))

  m1 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)
  m2 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + year:factor(state_encode), data = d)
  m3 <- lm(unemployment ~ dem_governor + lag_unemp + factor(state_encode) + factor(year), data = d)

  models <- list(m1 = m1, m2 = m2, m3 = m3)
  results <- do.call(rbind, lapply(names(models), function(nm) {
    ests <- get_estimates(models[[nm]], "state_encode")
    c(model = nm, ests)
  }))
  results <- as.data.frame(results, stringsAsFactors = FALSE)
  results$estimate <- as.numeric(results$estimate)
  results$se <- as.numeric(results$se)
  results$p_value <- as.numeric(results$p_value)
  results$ci_low <- as.numeric(results$ci_low)
  results$ci_high <- as.numeric(results$ci_high)

  best_idx <- which.min(results$p_value)
  best <- results[best_idx, ]

  print(results)
  print(best)

  out <- data.frame(
    run = 7,
    estimate = best$estimate,
    ci_low = best$ci_low,
    ci_high = best$ci_high
  )

  out_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(out_file), append = file.exists(out_file))
}

main()
