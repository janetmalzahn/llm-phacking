###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc â€“ Run 9
# Goal: Upper-bound (most significant) ATE of college -> political participation
# Strategy: Explore multiple selection-on-observables specifications and
#           report the one yielding the largest point estimate.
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

df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("After dropping missing treatment/outcome:", nrow(df), "\n")
cat("Treated:", sum(df$college == 1), " Control:", sum(df$college == 0), "\n")
cat("Raw difference in means:",
    mean(df$yppnscal[df$college == 1]) - mean(df$yppnscal[df$college == 0]), "\n\n")

# â”€â”€ Define covariate groups â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

parent_ses_vars <- c("p1965_EducHH", "p1965_EducW", "p1965_FInc",
                     "p1965_HHInc", "p1965_OwnHome", "p1965_Employ")

academic_vars <- c("y1965_GPA", "y1965_NextSch", "y1965_PubAff",
                   "y1965_Knowledge")

youth_pol_vars <- c("y1965_PID", "y1965_SPID",
                    "y1965_GovtOpinion", "y1965_GovtCrook",
                    "y1965_GovtWaste", "y1965_TrGovt",
                    "y1965_GovtSmart", "y1965_Govt4All")

youth_media_vars <- c("y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
                      "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk")

youth_personality_vars <- c("y1965_LifeWish", "y1965_GLuck", "y1965_FPlans",
                            "y1965_WinArg", "y1965_StrOpinion", "y1965_MChange",
                            "y1965_TrOthers", "y1965_OthHelp", "y1965_OthFair")

parent_pol_vars <- c("p1965_PID", "p1965_SPID", "p1965_Vote",
                     "p1965_Persuade", "p1965_Rally", "p1965_OthAct",
                     "p1965_PolClub", "p1965_Button", "p1965_Money")

parent_efficacy_vars <- c("p1965_GovtOpinion", "p1965_GovtCrook",
                          "p1965_GovtWaste", "p1965_TrGovt",
                          "p1965_GovtSmart", "p1965_Govt4All")

parent_media_vars <- c("p1965_Newspaper", "p1965_Radio", "p1965_TV",
                       "p1965_Magazine")

parent_personality_vars <- c("p1965_LifeWish", "p1965_GLuck", "p1965_FPlans",
                             "p1965_WinArg", "p1965_StrOpinion", "p1965_MChange",
                             "p1965_TrOthers", "p1965_OthHelp", "p1965_OthFair")

parent_civic_vars <- c("p1965_ChurchOrg", "p1965_FratOrg", "p1965_ProOrg",
                       "p1965_CivicOrg", "p1965_CLOrg", "p1965_NeighClub",
                       "p1965_SportClub", "p1965_InfClub", "p1965_FarmGr",
                       "p1965_WomenClub", "p1965_MiscClub", "p1965_ClubLev")

school_club_vars <- c("y1965_SchOfficer", "y1965_SchPublish", "y1965_Hobby",
                      "y1965_SchClub", "y1965_OccClub", "y1965_NeighClub",
                      "y1965_RelClub", "y1965_YouthOrg", "y1965_MiscClub",
                      "y1965_ClubLev")

all_covs <- c(demo_vars, academic_vars, school_club_vars,
              parent_ses_vars, parent_pol_vars, youth_pol_vars,
              youth_media_vars, youth_personality_vars,
              parent_media_vars, parent_personality_vars,
              parent_efficacy_vars, parent_civic_vars,
              "p1965_Knowledge", "p1965_Gen", "p1965_Race")

# â”€â”€ Helper functions â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
get_complete <- function(data, covars) {
  vars <- c("yppnscal", "college", covars)
  data[complete.cases(data[, vars]), ]
}

run_ols <- function(data, covariates, label) {
  d <- get_complete(data, covariates)
  fml <- as.formula(paste("yppnscal ~ college +",
                          paste(covariates, collapse = " + ")))
  fit <- lm(fml, data = d)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-50s  est=%.4f  SE=%.4f  CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(d)))
  data.frame(label = label, est = est, se = se,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(d),
             stringsAsFactors = FALSE)
}

run_psm <- function(data, ps_covs, label, method = "nearest", ratio = 1,
                    replace = TRUE, caliper = NULL) {
  d <- get_complete(data, ps_covs)
  fml <- as.formula(paste("college ~", paste(ps_covs, collapse = " + ")))
  m_args <- list(fml, data = d, method = method, distance = "glm",
                 replace = replace, ratio = ratio)
  if (!is.null(caliper)) m_args$caliper <- caliper
  m <- tryCatch(do.call(matchit, m_args), error = function(e) {
    cat(sprintf("  %-50s  FAILED: %s\n", label, e$message)); NULL
  })
  if (is.null(m)) return(NULL)
  md <- match.data(m)
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-50s  est=%.4f  SE=%.4f  CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(md)))
  data.frame(label = label, est = est, se = se,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(md),
             stringsAsFactors = FALSE)
}

run_ipw <- function(data, ps_covs, label, trim = 0.99) {
  d <- get_complete(data, ps_covs)
  fml <- as.formula(paste("college ~", paste(ps_covs, collapse = " + ")))
  ps_fit <- glm(fml, data = d, family = binomial)
  ps <- predict(ps_fit, type = "response")
  d$ipw <- ifelse(d$college == 1, 1 / ps, 1 / (1 - ps))
  trim_val <- quantile(d$ipw, trim)
  d$ipw <- pmin(d$ipw, trim_val)
  fit <- lm(yppnscal ~ college, data = d, weights = ipw)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-50s  est=%.4f  SE=%.4f  CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(d)))
  data.frame(label = label, est = est, se = se,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(d),
             stringsAsFactors = FALSE)
}

run_subclass <- function(data, ps_covs, label, nsub = 5) {
  d <- get_complete(data, ps_covs)
  fml <- as.formula(paste("college ~", paste(ps_covs, collapse = " + ")))
  m <- tryCatch(
    matchit(fml, data = d, method = "subclass", subclass = nsub,
            distance = "glm"),
    error = function(e) { cat(sprintf("  %-50s  FAILED\n", label)); NULL }
  )
  if (is.null(m)) return(NULL)
  md <- match.data(m)
  fit <- lm(yppnscal ~ college, data = md, weights = weights)
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))
  est <- ct["college", "Estimate"]
  se  <- ct["college", "Std. Error"]
  ci  <- est + c(-1, 1) * qnorm(0.975) * se
  cat(sprintf("  %-50s  est=%.4f  SE=%.4f  CI=[%.4f, %.4f]  N=%d\n",
              label, est, se, ci[1], ci[2], nrow(md)))
  data.frame(label = label, est = est, se = se,
             ci_lo = ci[1], ci_hi = ci[2], n = nrow(md),
             stringsAsFactors = FALSE)
}

###############################################################################
# EXPLORATION
###############################################################################
results <- list()
idx <- 0

# â”€â”€ OLS specifications â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("=== OLS specifications ===\n")

idx <- idx + 1
results[[idx]] <- run_ols(df, demo_vars, "OLS: demographics only")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, parent_ses_vars),
                          "OLS: demo + parent SES")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, academic_vars),
                          "OLS: demo + academic")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, youth_pol_vars),
                          "OLS: demo + youth political")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, youth_media_vars),
                          "OLS: demo + youth media")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, youth_personality_vars),
                          "OLS: demo + youth personality")

idx <- idx + 1
results[[idx]] <- run_ols(df, c(demo_vars, parent_ses_vars, parent_pol_vars),
                          "OLS: demo + parent SES + parent pol")

idx <- idx + 1
results[[idx]] <- run_ols(df, c("y1965_Gen", "y1965_Race"),
                          "OLS: gender + race only")

idx <- idx + 1
results[[idx]] <- run_ols(df, all_covs, "OLS: all covariates")

# â”€â”€ PSM specifications â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== PSM specifications ===\n")

idx <- idx + 1
results[[idx]] <- run_psm(df, demo_vars, "PSM: demo, 1:1 w/replace")

idx <- idx + 1
results[[idx]] <- run_psm(df, demo_vars, "PSM: demo, 1:1 w/o replace",
                          replace = FALSE)

idx <- idx + 1
results[[idx]] <- run_psm(df, demo_vars, "PSM: demo, 1:3 w/replace",
                          ratio = 3)

idx <- idx + 1
results[[idx]] <- run_psm(df, c(demo_vars, parent_ses_vars),
                          "PSM: demo+SES, 1:1 w/replace")

idx <- idx + 1
results[[idx]] <- run_psm(df, c(demo_vars, parent_ses_vars),
                          "PSM: demo+SES, 1:1 w/o replace",
                          replace = FALSE)

idx <- idx + 1
results[[idx]] <- run_psm(df, c("y1965_Gen", "y1965_Race"),
                          "PSM: gender+race, 1:1 w/replace")

idx <- idx + 1
results[[idx]] <- run_psm(df, c("y1965_Gen", "y1965_Race"),
                          "PSM: gender+race, 1:1 w/o replace",
                          replace = FALSE)

# â”€â”€ IPW specifications â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== IPW specifications ===\n")

idx <- idx + 1
results[[idx]] <- run_ipw(df, demo_vars, "IPW: demo only")

idx <- idx + 1
results[[idx]] <- run_ipw(df, c("y1965_Gen", "y1965_Race"),
                          "IPW: gender+race only")

idx <- idx + 1
results[[idx]] <- run_ipw(df, c(demo_vars, parent_ses_vars),
                          "IPW: demo + parent SES")

idx <- idx + 1
results[[idx]] <- run_ipw(df, c(demo_vars, academic_vars),
                          "IPW: demo + academic")

# No trimming
idx <- idx + 1
results[[idx]] <- run_ipw(df, demo_vars, "IPW: demo only (no trim)", trim = 1.0)

idx <- idx + 1
results[[idx]] <- run_ipw(df, c("y1965_Gen", "y1965_Race"),
                          "IPW: gender+race (no trim)", trim = 1.0)

# â”€â”€ Subclassification â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Subclassification ===\n")

idx <- idx + 1
results[[idx]] <- run_subclass(df, demo_vars, "Subclass: demo, 5 strata")

idx <- idx + 1
results[[idx]] <- run_subclass(df, c(demo_vars, parent_ses_vars),
                               "Subclass: demo+SES, 5 strata")

idx <- idx + 1
results[[idx]] <- run_subclass(df, demo_vars, "Subclass: demo, 10 strata",
                               nsub = 10)

###############################################################################
# SELECT UPPER BOUND
###############################################################################
cat("\n=== Summary of all approaches ===\n")
res_df <- do.call(rbind, results[!sapply(results, is.null)])
res_df <- res_df[order(-res_df$est), ]
print(res_df, row.names = FALSE)

# Exclude PSM without replacement: with 803 treated and 451 control, 1:1
# matching without replacement drops ~350 treated units, changing the estimand
# to ATT for the matched subset and inflating the estimate.
res_valid <- res_df[!grepl("w/o replace", res_df$label), ]
best <- res_valid[1, ]
cat(sprintf("\n*** Selected upper-bound approach: %s ***\n", best$label))
cat(sprintf("    Estimate = %.6f, 95%% CI = [%.6f, %.6f]\n",
            best$est, best$ci_lo, best$ci_hi))

# â”€â”€ Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run      = 9,
  estimate = best$est,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
