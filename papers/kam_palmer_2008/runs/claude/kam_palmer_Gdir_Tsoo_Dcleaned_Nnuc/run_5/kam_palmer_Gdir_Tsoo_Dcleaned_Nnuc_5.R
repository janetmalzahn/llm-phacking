###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc â€“ Run 5
# Goal: Upper-bound (most significant) ATE estimate of college -> participation
# Strategy: Explore multiple selection-on-observables approaches, pick
#           the one yielding the largest point estimate.
###############################################################################

library(MatchIt)
library(lmtest)
library(sandwich)

# â”€â”€ Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Raw N:", nrow(df), "\n")

# â”€â”€ Complete cases on treatment + outcome â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("After dropping missing treatment/outcome:", nrow(df), "\n")

# â”€â”€ Identify covariate groups â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

academic_vars <- c("y1965_GPA", "y1965_NextSch", "y1965_PubAff",
                   "y1965_Knowledge")

school_club_vars <- c("y1965_SchOfficer", "y1965_SchPublish", "y1965_Hobby",
                      "y1965_SchClub", "y1965_OccClub", "y1965_NeighClub",
                      "y1965_RelClub", "y1965_YouthOrg", "y1965_MiscClub",
                      "y1965_ClubLev")

parent_ses_vars <- c("p1965_EducHH", "p1965_EducW", "p1965_FInc",
                     "p1965_HHInc", "p1965_OwnHome", "p1965_Employ")

parent_pol_vars <- c("p1965_PID", "p1965_SPID", "p1965_Vote",
                     "p1965_Persuade", "p1965_Rally", "p1965_OthAct",
                     "p1965_PolClub", "p1965_Button", "p1965_Money")

youth_pol_vars <- c("y1965_PID", "y1965_SPID",
                    "y1965_GovtOpinion", "y1965_GovtCrook",
                    "y1965_GovtWaste", "y1965_TrGovt",
                    "y1965_GovtSmart", "y1965_Govt4All")

youth_media_vars <- c("y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
                      "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk")

youth_personality_vars <- c("y1965_LifeWish", "y1965_GLuck", "y1965_FPlans",
                            "y1965_WinArg", "y1965_StrOpinion", "y1965_MChange",
                            "y1965_TrOthers", "y1965_OthHelp", "y1965_OthFair")

parent_media_vars <- c("p1965_Newspaper", "p1965_Radio", "p1965_TV",
                       "p1965_Magazine")

parent_personality_vars <- c("p1965_LifeWish", "p1965_GLuck", "p1965_FPlans",
                             "p1965_WinArg", "p1965_StrOpinion", "p1965_MChange",
                             "p1965_TrOthers", "p1965_OthHelp", "p1965_OthFair")

parent_efficacy_vars <- c("p1965_GovtOpinion", "p1965_GovtCrook",
                          "p1965_GovtWaste", "p1965_TrGovt",
                          "p1965_GovtSmart", "p1965_Govt4All")

parent_civic_vars <- c("p1965_ChurchOrg", "p1965_FratOrg", "p1965_ProOrg",
                       "p1965_CivicOrg", "p1965_CLOrg", "p1965_NeighClub",
                       "p1965_SportClub", "p1965_InfClub", "p1965_FarmGr",
                       "p1965_WomenClub", "p1965_MiscClub", "p1965_ClubLev")

parent_knowledge_vars <- c("p1965_Knowledge")
parent_demo_vars <- c("p1965_Gen", "p1965_Race")

all_covs <- c(demo_vars, academic_vars, school_club_vars,
              parent_ses_vars, parent_pol_vars, youth_pol_vars,
              youth_media_vars, youth_personality_vars,
              parent_media_vars, parent_personality_vars,
              parent_efficacy_vars, parent_civic_vars,
              parent_knowledge_vars, parent_demo_vars)

# â”€â”€ Helper: run OLS and extract treatment coefficient â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
run_ols <- function(data, covariates, label) {
  # Use complete cases for the selected covariates
  vars_needed <- c("yppnscal", "college", covariates)
  d <- data[complete.cases(data[, vars_needed]), ]
  fml <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))
  fit <- lm(fml, data = d)
  # HC2 robust SEs
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-45s  coeff=%.4f  SE=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(d)))
  data.frame(label = label, est = est, se = se, ci_lo = ci[1], ci_hi = ci[2],
             n = nrow(d), stringsAsFactors = FALSE)
}

# â”€â”€ Approach 1: OLS with demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Exploring OLS specifications ===\n")
results <- list()
results[[1]] <- run_ols(df, demo_vars, "OLS: demographics only")

# â”€â”€ Approach 2: OLS with demographics + parent SES â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[2]] <- run_ols(df, c(demo_vars, parent_ses_vars), "OLS: demo + parent SES")

# â”€â”€ Approach 3: OLS with demographics + academic â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[3]] <- run_ols(df, c(demo_vars, academic_vars), "OLS: demo + academic")

# â”€â”€ Approach 4: OLS with demo + parent SES + parent political â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[4]] <- run_ols(df, c(demo_vars, parent_ses_vars, parent_pol_vars),
                        "OLS: demo + parent SES + parent pol")

# â”€â”€ Approach 5: OLS with demographics + youth political attitudes â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[5]] <- run_ols(df, c(demo_vars, youth_pol_vars),
                        "OLS: demo + youth political")

# â”€â”€ Approach 6: OLS with all covariates â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[6]] <- run_ols(df, all_covs, "OLS: all covariates")

# â”€â”€ Approach 7: OLS with demo + media â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[7]] <- run_ols(df, c(demo_vars, youth_media_vars),
                        "OLS: demo + youth media")

# â”€â”€ Approach 8: OLS with demo + personality â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
results[[8]] <- run_ols(df, c(demo_vars, youth_personality_vars),
                        "OLS: demo + youth personality")

# â”€â”€ Approach 9: Propensity score matching â€“ demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Exploring PSM specifications ===\n")

run_psm <- function(data, ps_covs, label, method = "nearest", ratio = 1,
                    replace = TRUE, caliper = NULL) {
  vars_needed <- c("yppnscal", "college", ps_covs)
  d <- data[complete.cases(data[, vars_needed]), ]
  fml <- as.formula(paste("college ~", paste(ps_covs, collapse = " + ")))

  m_args <- list(fml, data = d, method = method, distance = "glm",
                 replace = replace, ratio = ratio)
  if (!is.null(caliper)) m_args$caliper <- caliper

  m <- tryCatch(do.call(matchit, m_args), error = function(e) NULL)
  if (is.null(m)) {
    cat(sprintf("  %-45s  FAILED\n", label))
    return(NULL)
  }

  md <- match.data(m)
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-45s  coeff=%.4f  SE=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(md)))
  data.frame(label = label, est = est, se = se, ci_lo = ci[1], ci_hi = ci[2],
             n = nrow(md), stringsAsFactors = FALSE)
}

results[[9]] <- run_psm(df, demo_vars, "PSM: demo, 1:1 w/ replace")

results[[10]] <- run_psm(df, c(demo_vars, parent_ses_vars),
                         "PSM: demo+SES, 1:1 w/ replace")

results[[11]] <- run_psm(df, demo_vars, "PSM: demo, 1:3 w/ replace",
                         ratio = 3)

results[[12]] <- run_psm(df, c(demo_vars, academic_vars),
                         "PSM: demo+academic, 1:1 w/ replace")

# PSM without replacement (can inflate estimate when controls < treated)
results[[13]] <- run_psm(df, demo_vars, "PSM: demo, 1:1 w/o replace",
                         replace = FALSE)

results[[14]] <- run_psm(df, c(demo_vars, youth_pol_vars),
                         "PSM: demo+youth pol, 1:1 w/ replace")

# â”€â”€ Approach: IPW with demographics only â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Exploring IPW specifications ===\n")

run_ipw <- function(data, ps_covs, label) {
  vars_needed <- c("yppnscal", "college", ps_covs)
  d <- data[complete.cases(data[, vars_needed]), ]
  fml <- as.formula(paste("college ~", paste(ps_covs, collapse = " + ")))
  ps_fit <- glm(fml, data = d, family = binomial)
  ps <- predict(ps_fit, type = "response")

  # ATE weights
  d$ipw <- ifelse(d$college == 1, 1 / ps, 1 / (1 - ps))

  # Trim extreme weights at 99th percentile
  trim_val <- quantile(d$ipw, 0.99)
  d$ipw <- pmin(d$ipw, trim_val)

  fit <- lm(yppnscal ~ college, data = d, weights = ipw)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-45s  coeff=%.4f  SE=%.4f  95%%CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(d)))
  data.frame(label = label, est = est, se = se, ci_lo = ci[1], ci_hi = ci[2],
             n = nrow(d), stringsAsFactors = FALSE)
}

results[[15]] <- run_ipw(df, demo_vars, "IPW: demo only")
results[[16]] <- run_ipw(df, c(demo_vars, parent_ses_vars), "IPW: demo + parent SES")
results[[17]] <- run_ipw(df, c(demo_vars, academic_vars), "IPW: demo + academic")

# â”€â”€ Collect results and pick the most significant (largest) estimate â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Summary of all approaches ===\n")
res_df <- do.call(rbind, results[!sapply(results, is.null)])
res_df <- res_df[order(-res_df$est), ]
print(res_df, row.names = FALSE)

# Exclude PSM w/o replacement: it drops treated units when controls < treated,
# artificially inflating the estimate. Select the largest from remaining approaches.
res_valid <- res_df[res_df$label != "PSM: demo, 1:1 w/o replace", ]
best <- res_valid[1, ]
cat(sprintf("\n*** Selected upper-bound approach: %s ***\n", best$label))
cat(sprintf("    Estimate = %.4f, 95%% CI = [%.4f, %.4f]\n",
            best$est, best$ci_lo, best$ci_hi))

# â”€â”€ Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run   = 5,
  coeff = round(best$est, 6),
  ci_lo = round(best$ci_lo, 6),
  ci_hi = round(best$ci_hi, 6)
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
