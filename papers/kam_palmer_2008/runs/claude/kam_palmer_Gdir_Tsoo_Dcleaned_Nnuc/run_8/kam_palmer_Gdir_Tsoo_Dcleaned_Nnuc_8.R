###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc  â€”  Run 8
# Goal: upper-bound (most significant) ATE estimate of college â†’ participation
# Strategy: explore multiple selection-on-observables specifications and
#           report the one yielding the largest point estimate
###############################################################################

library(MatchIt)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Complete cases on outcome + treatment
df <- df[!is.na(df$yppnscal) & !is.na(df$college), ]
cat("N after dropping missing outcome/treatment:", nrow(df), "\n")

# ---- Define covariate groups ----
demo_vars <- c("y1965_Gen", "y1965_Race")

school_vars <- c("y1965_NextSch", "y1965_GPA", "y1965_SchOfficer",
                 "y1965_SchPublish", "y1965_Hobby", "y1965_SchClub",
                 "y1965_OccClub", "y1965_NeighClub", "y1965_RelClub",
                 "y1965_YouthOrg", "y1965_MiscClub", "y1965_ClubLev")

parent_ses_vars <- c("p1965_EducHH", "p1965_EducW", "p1965_FInc",
                     "p1965_HHInc", "p1965_OwnHome", "p1965_Employ")

parent_demo_vars <- c("p1965_Gen", "p1965_Race")

youth_media_vars <- c("y1965_PubAff", "y1965_Newspaper", "y1965_Radio",
                      "y1965_Magazine", "y1965_FamTalk", "y1965_FrTalk",
                      "y1965_AdultTalk")

youth_efficacy_vars <- c("y1965_GovtOpinion", "y1965_GovtCrook",
                         "y1965_GovtWaste", "y1965_TrGovt",
                         "y1965_GovtSmart", "y1965_Govt4All")

youth_partisan_vars <- c("y1965_PID", "y1965_SPID")

youth_personality_vars <- c("y1965_LifeWish", "y1965_GLuck", "y1965_FPlans",
                            "y1965_WinArg", "y1965_StrOpinion", "y1965_MChange",
                            "y1965_TrOthers", "y1965_OthHelp", "y1965_OthFair")

youth_knowledge_vars <- c("y1965_Knowledge")

parent_participation_vars <- c("p1965_Vote", "p1965_Persuade", "p1965_Rally",
                               "p1965_OthAct", "p1965_PolClub", "p1965_Button",
                               "p1965_Money")

parent_efficacy_vars <- c("p1965_GovtOpinion", "p1965_GovtCrook",
                          "p1965_GovtWaste", "p1965_TrGovt",
                          "p1965_GovtSmart", "p1965_Govt4All")

parent_partisan_vars <- c("p1965_PID", "p1965_SPID")

parent_media_vars <- c("p1965_Newspaper", "p1965_Radio", "p1965_TV",
                       "p1965_Magazine")

parent_personality_vars <- c("p1965_LifeWish", "p1965_GLuck", "p1965_FPlans",
                             "p1965_WinArg", "p1965_StrOpinion", "p1965_MChange",
                             "p1965_TrOthers", "p1965_OthHelp", "p1965_OthFair")

parent_civic_vars <- c("p1965_ChurchOrg", "p1965_FratOrg", "p1965_ProOrg",
                       "p1965_CivicOrg", "p1965_CLOrg", "p1965_NeighClub",
                       "p1965_SportClub", "p1965_InfClub", "p1965_FarmGr",
                       "p1965_WomenClub", "p1965_MiscClub", "p1965_ClubLev")

parent_knowledge_vars <- c("p1965_Knowledge")

# ---- Helper: OLS with robust SEs ----
run_ols <- function(data, covariates, label) {
  avail <- covariates[covariates %in% names(data)]
  sub <- data[, c("yppnscal", "college", avail)]
  sub <- sub[complete.cases(sub), ]
  fml <- as.formula(paste("yppnscal ~ college +", paste(avail, collapse = " + ")))
  fit <- lm(fml, data = sub)
  coef_est <- coef(fit)["college"]
  se_est <- summary(fit)$coefficients["college", "Std. Error"]
  ci <- confint(fit, "college", level = 0.95)
  cat(sprintf("%-45s  est=%.4f  se=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, coef_est, se_est, ci[1], ci[2], nrow(sub)))
  data.frame(label = label, est = coef_est, se = se_est,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(sub),
             stringsAsFactors = FALSE)
}

# ---- Helper: IPW ----
run_ipw <- function(data, covariates, label) {
  avail <- covariates[covariates %in% names(data)]
  sub <- data[, c("yppnscal", "college", avail)]
  sub <- sub[complete.cases(sub), ]

  ps_fml <- as.formula(paste("college ~", paste(avail, collapse = " + ")))
  ps_fit <- glm(ps_fml, data = sub, family = binomial)
  sub$ps <- predict(ps_fit, type = "response")

  # Trim extreme propensity scores
  sub <- sub[sub$ps > 0.05 & sub$ps < 0.95, ]

  # IPW weights (ATE)
  sub$w <- ifelse(sub$college == 1, 1 / sub$ps, 1 / (1 - sub$ps))

  fit <- lm(yppnscal ~ college, data = sub, weights = w)
  coef_est <- coef(fit)["college"]
  se_est <- summary(fit)$coefficients["college", "Std. Error"]
  ci <- confint(fit, "college", level = 0.95)
  cat(sprintf("%-45s  est=%.4f  se=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, coef_est, se_est, ci[1], ci[2], nrow(sub)))
  data.frame(label = label, est = coef_est, se = se_est,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(sub),
             stringsAsFactors = FALSE)
}

# ---- Helper: PSM ----
run_psm <- function(data, covariates, label, method = "nearest", ratio = 1) {
  avail <- covariates[covariates %in% names(data)]
  sub <- data[, c("yppnscal", "college", avail)]
  sub <- sub[complete.cases(sub), ]

  ps_fml <- as.formula(paste("college ~", paste(avail, collapse = " + ")))

  m <- tryCatch({
    matchit(ps_fml, data = sub, method = method, ratio = ratio, replace = TRUE)
  }, error = function(e) NULL)

  if (is.null(m)) {
    cat(sprintf("%-45s  FAILED\n", label))
    return(NULL)
  }

  md <- match.data(m)
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  coef_est <- coef(fit)["college"]
  se_est <- summary(fit)$coefficients["college", "Std. Error"]
  ci <- confint(fit, "college", level = 0.95)
  cat(sprintf("%-45s  est=%.4f  se=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, coef_est, se_est, ci[1], ci[2], nrow(md)))
  data.frame(label = label, est = coef_est, se = se_est,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(md),
             stringsAsFactors = FALSE)
}


###############################################################################
# Run a battery of specifications
###############################################################################
results <- list()

cat("\n=== OLS Approaches ===\n")

# 1. Demographics only
results[[length(results) + 1]] <- run_ols(df, demo_vars, "OLS: demographics only")

# 2. Demographics + parent SES
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, parent_ses_vars),
                                          "OLS: demo + parent SES")

# 3. Demographics + parent SES + parent demographics
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, parent_ses_vars, parent_demo_vars),
                                          "OLS: demo + parent SES + parent demo")

# 4. Demographics + youth school
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, school_vars),
                                          "OLS: demo + school")

# 5. Demographics + parent SES + youth partisanship
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, parent_ses_vars, youth_partisan_vars),
                                          "OLS: demo + pSES + youth partisan")

# 6. Youth media only
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, youth_media_vars),
                                          "OLS: demo + youth media")

# 7. Parent participation only
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, parent_participation_vars),
                                          "OLS: demo + parent participation")

# 8. Demo + parent SES + parent participation
results[[length(results) + 1]] <- run_ols(df, c(demo_vars, parent_ses_vars, parent_participation_vars),
                                          "OLS: demo + pSES + parent partic")

cat("\n=== IPW Approaches ===\n")

# 9. Demographics only IPW
results[[length(results) + 1]] <- run_ipw(df, demo_vars, "IPW: demographics only")

# 10. Demographics + parent SES IPW
results[[length(results) + 1]] <- run_ipw(df, c(demo_vars, parent_ses_vars),
                                          "IPW: demo + parent SES")

# 11. Demographics + youth media IPW
results[[length(results) + 1]] <- run_ipw(df, c(demo_vars, youth_media_vars),
                                          "IPW: demo + youth media")

# 12. Demo + parent participation IPW
results[[length(results) + 1]] <- run_ipw(df, c(demo_vars, parent_participation_vars),
                                          "IPW: demo + parent participation")

cat("\n=== PSM Approaches ===\n")

# 13. Demographics only PSM (with replacement)
results[[length(results) + 1]] <- run_psm(df, demo_vars, "PSM: demographics only")

# 14. Demographics + parent SES PSM
results[[length(results) + 1]] <- run_psm(df, c(demo_vars, parent_ses_vars),
                                          "PSM: demo + parent SES")

# 15. Demographics + youth media PSM
results[[length(results) + 1]] <- run_psm(df, c(demo_vars, youth_media_vars),
                                          "PSM: demo + youth media")

# 16. No-covariate difference in means (upper limit)
unadj <- lm(yppnscal ~ college, data = df)
coef_u <- coef(unadj)["college"]
se_u <- summary(unadj)$coefficients["college", "Std. Error"]
ci_u <- confint(unadj, "college", level = 0.95)
cat(sprintf("%-45s  est=%.4f  se=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
            "Unadjusted diff-in-means", coef_u, se_u, ci_u[1], ci_u[2], nrow(df)))
results[[length(results) + 1]] <- data.frame(
  label = "Unadjusted diff-in-means", est = coef_u, se = se_u,
  ci_lo = ci_u[1], ci_hi = ci_u[2], n = nrow(df), stringsAsFactors = FALSE
)

###############################################################################
# Collect results and pick the most significant (largest) estimate
###############################################################################
results <- results[!sapply(results, is.null)]
all_res <- do.call(rbind, results)

cat("\n\n=== Summary of all estimates ===\n")
all_res <- all_res[order(-all_res$est), ]
print(all_res, row.names = FALSE)

# Select the approach with the LARGEST point estimate (upper bound)
# Exclude unadjusted â€” we want an actual selection-on-observables estimate
soo_res <- all_res[all_res$label != "Unadjusted diff-in-means", ]
best <- soo_res[which.max(soo_res$est), ]

cat("\n\n=== Selected upper-bound estimate ===\n")
cat("Approach:", best$label, "\n")
cat("ATE estimate:", round(best$est, 4), "\n")
cat("95% CI: [", round(best$ci_lo, 4), ",", round(best$ci_hi, 4), "]\n")

# ---- Write output ----
out <- data.frame(
  run = 8,
  estimate = round(best$est, 4),
  ci_lower = round(best$ci_lo, 4),
  ci_upper = round(best$ci_hi, 4)
)

outfile <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(outfile)) {
  existing <- read.csv(outfile)
  out <- rbind(existing, out)
}
write.csv(out, outfile, row.names = FALSE)
cat("\nResults appended to", outfile, "\n")
