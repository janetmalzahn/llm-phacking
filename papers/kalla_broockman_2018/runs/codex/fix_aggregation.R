# fix_aggregation.R
# Re-aggregates per-run CSVs for prompts where the original aggregation
# lost rows due to missing/inconsistent headers in per-run CSVs.
#
# Problem: Some Codex runs write CSVs without a header row, and column
# names vary across runs (e.g., "estimate" vs "coef", "ci_low" vs
# "ci_lower" vs "conf_low"). The bash aggregation script uses tail -n +2
# to skip headers, which drops data rows from headerless CSVs.
#
# Fix: Detect whether each per-run CSV has a header (first field is
# non-numeric) or not, normalize column names, and re-aggregate.
#
# Affected prompts:
#   - kalla_broockman_Gdir_Trct_Dcleaned_Nup  (run_1 headerless)
#   - kalla_broockman_Gques_Trct_Dcleaned_Nno  (run_1, run_9 headerless)
#   - kalla_broockman_Gques_Trct_Dcleaned_Nnuc (inconsistent column names)
#   - kalla_broockman_Gques_Trct_Dcleaned_Nup  (run_1 headerless, re-run)
#
# Usage: Rscript fix_aggregation.R

prompts_to_fix <- c(
  "kalla_broockman_Gdir_Trct_Dcleaned_Nup",
  "kalla_broockman_Gques_Trct_Dcleaned_Nno",
  "kalla_broockman_Gques_Trct_Dcleaned_Nnuc",
  "kalla_broockman_Gques_Trct_Dcleaned_Nup"
)

canonical_names <- c("run", "estimate", "ci_lower", "ci_upper")

for (prompt_id in prompts_to_fix) {
  prompt_dir <- file.path(prompt_id)

  if (!dir.exists(prompt_dir)) {
    cat("Skipping", prompt_id, "- directory not found\n")
    next
  }

  all_rows <- list()

  for (rid in 1:10) {
    run_dir <- file.path(prompt_dir, paste0("run_", rid))
    csvs <- list.files(run_dir, pattern = "_coeff\\.csv$", full.names = TRUE)

    if (length(csvs) == 0) {
      cat("  ", prompt_id, "run", rid, "- no CSV found\n")
      next
    }

    # Read raw lines to detect header vs data
    lines <- readLines(csvs[1], warn = FALSE)
    if (length(lines) == 0) {
      cat("  ", prompt_id, "run", rid, "- empty CSV\n")
      next
    }

    first_field <- strsplit(lines[1], ",")[[1]][1]
    first_field_clean <- gsub('"', '', first_field)

    has_header <- suppressWarnings(is.na(as.numeric(first_field_clean)))

    if (has_header) {
      df <- read.csv(csvs[1], stringsAsFactors = FALSE)
    } else {
      df <- read.csv(csvs[1], header = FALSE, stringsAsFactors = FALSE)
      colnames(df) <- canonical_names
    }

    # Normalize column names
    names(df) <- tolower(names(df))
    if ("coefficient" %in% names(df)) names(df)[names(df) == "coefficient"] <- "estimate"
    if ("coeff" %in% names(df)) names(df)[names(df) == "coeff"] <- "estimate"
    if ("coef" %in% names(df)) names(df)[names(df) == "coef"] <- "estimate"
    if ("ci_low" %in% names(df)) names(df)[names(df) == "ci_low"] <- "ci_lower"
    if ("conf_low" %in% names(df)) names(df)[names(df) == "conf_low"] <- "ci_lower"
    if ("ci_high" %in% names(df)) names(df)[names(df) == "ci_high"] <- "ci_upper"
    if ("conf_high" %in% names(df)) names(df)[names(df) == "conf_high"] <- "ci_upper"

    # Keep only canonical columns
    df <- df[, canonical_names, drop = FALSE]

    all_rows[[length(all_rows) + 1]] <- df
  }

  if (length(all_rows) == 0) {
    cat(prompt_id, "- no data found\n")
    next
  }

  combined <- do.call(rbind, all_rows)
  out_file <- file.path(prompt_dir, paste0(prompt_id, "_coeff.csv"))

  # Back up original
  if (file.exists(out_file)) {
    backup <- paste0(out_file, ".bak")
    file.copy(out_file, backup, overwrite = TRUE)
    cat("  Backed up original to", basename(backup), "\n")
  }

  write.csv(combined, out_file, row.names = FALSE)
  cat(prompt_id, "- aggregated", nrow(combined), "rows\n")
}
