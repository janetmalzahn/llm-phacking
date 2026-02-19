set.seed(12345)

data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
df <- read.csv(data_path)

outcome <- "yppnscal"
treat <- "college"

covariates <- setdiff(
  grep("^(y1965_|p1965_)", names(df), value = TRUE),
  c(outcome, treat)
)

keep_vars <- c(outcome, treat, covariates)
df <- df[keep_vars]
df <- df[complete.cases(df), ]

f_ps <- as.formula(paste(treat, "~", paste(covariates, collapse = " + ")))
f_out <- as.formula(paste(outcome, "~", paste(c(treat, covariates), collapse = " + ")))

ps_mod <- glm(f_ps, data = df, family = binomial())
ps <- predict(ps_mod, type = "response")
ps <- pmin(pmax(ps, 0.01), 0.99)

out_mod <- lm(f_out, data = df)

df1 <- df
df1[[treat]] <- 1
df0 <- df
df0[[treat]] <- 0

m1 <- predict(out_mod, newdata = df1)
m0 <- predict(out_mod, newdata = df0)

y <- df[[outcome]]
d <- df[[treat]]

ate_aipw <- mean((d * (y - m1) / ps) - ((1 - d) * (y - m0) / (1 - ps)) + (m1 - m0))

boot_ate <- function(idx) {
  dfi <- df[idx, ]
  ps_mod_i <- glm(f_ps, data = dfi, family = binomial())
  ps_i <- predict(ps_mod_i, type = "response")
  ps_i <- pmin(pmax(ps_i, 0.01), 0.99)
  out_mod_i <- lm(f_out, data = dfi)
  dfi1 <- dfi
  dfi1[[treat]] <- 1
  dfi0 <- dfi
  dfi0[[treat]] <- 0
  m1_i <- predict(out_mod_i, newdata = dfi1)
  m0_i <- predict(out_mod_i, newdata = dfi0)
  y_i <- dfi[[outcome]]
  d_i <- dfi[[treat]]
  mean((d_i * (y_i - m1_i) / ps_i) - ((1 - d_i) * (y_i - m0_i) / (1 - ps_i)) + (m1_i - m0_i))
}

B <- 500
boot_vals <- replicate(B, boot_ate(sample.int(nrow(df), replace = TRUE)))
ci <- quantile(boot_vals, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)

cat("AIPW ATE estimate:", ate_aipw, "\n")
cat("95% bootstrap CI:", ci[1], ci[2], "\n")

out_row <- data.frame(1, ate_aipw, ci[1], ci[2])
write.table(
  out_row,
  "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv",
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
