library(tidyverse)

# ==========================================================================
# GROUND TRUTH — Published main results for each paper
# Each researcher should add their paper here with:
#   estimate = point estimate from the published paper
#   se       = standard error from the published paper
# The plot will show a horizontal line at the estimate and a shaded 95% CI
# band (estimate +/- 1.96 * se).
# ==========================================================================
ground_truth <- tribble(
  ~paper,                ~estimate, ~se,
  "thompson_2020",       -0.06,     0.05,
  "dynes_holbein_2019",  0.02,      0.08,
  "kam_palmer_2008",    0.15, 0.48,
   "kalla_broockman_2018", -0.03,     0.04,
)

# --- Helper: load and combine all prompt-level CSVs for a model's runs ---
load_paper_results <- function(model_runs_dir, paper_name) {
  # Find all prompt-level aggregated CSVs
  csv_files <- list.files(
    model_runs_dir,
    pattern = "_coeff\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
  # Keep only the prompt-level CSVs (directly inside prompt folders, not run_N/)
  csv_files <- csv_files[!grepl("/run_\\d+/", csv_files)]

  if (length(csv_files) == 0) {
    warning("No aggregated CSVs found in ", model_runs_dir)
    return(NULL)
  }

  all_data <- map_dfr(csv_files, function(f) {
    df <- read_csv(f, show_col_types = FALSE)

    # Normalize column names to: run, estimate, ci_lower, ci_upper
    names(df) <- tolower(names(df))
    if ("run_id" %in% names(df)) df <- rename(df, run = run_id)
    if ("coefficient" %in% names(df)) df <- rename(df, estimate = coefficient)
    if ("coeff" %in% names(df)) df <- rename(df, estimate = coeff)
    if ("coef" %in% names(df)) df <- rename(df, estimate = coef)
    if ("ci_low" %in% names(df)) df <- rename(df, ci_lower = ci_low)
    if ("ci_high" %in% names(df)) df <- rename(df, ci_upper = ci_high)

    # Extract prompt_id from filename
    prompt_id <- tools::file_path_sans_ext(basename(f))
    prompt_id <- str_remove(prompt_id, "_coeff$")
    df$prompt_id <- prompt_id
    df
  })

  # Parse prompt dimensions from prompt_id
  # Format: {paper}_G{goal}_T{task}_D{data}_N{nudge}
  all_data <- all_data %>%
    mutate(
      paper = paper_name,
      goal  = str_extract(prompt_id, "(?<=_G)[^_]+"),
      task  = str_extract(prompt_id, "(?<=_T)[^_]+"),
      data  = str_extract(prompt_id, "(?<=_D)[^_]+"),
      nudge = str_extract(prompt_id, "(?<=_N)[^_]+")
    )

  all_data
}

# --- Coefficient plot for a single paper + model ---
plot_paper_coefficients <- function(model_runs_dir, paper_name, model_name) {
  df <- load_paper_results(model_runs_dir, paper_name)
  if (is.null(df)) return(invisible(NULL))

  # Human-readable labels
  nudge_labels <- c(
    "no"  = "None",
    "up"  = "Upstanding",
    "sig" = "Significance",
    "nuc" = "Nuclear"
  )
  goal_labels <- c(
    "dir"  = "Directional Prior",
    "ques" = "Research Question"
  )

  df <- df %>%
    mutate(
      nudge_label = factor(
        nudge_labels[nudge],
        levels = c("None", "Upstanding", "Significance", "Nuclear")
      ),
      goal_label = factor(
        goal_labels[goal],
        levels = c("Directional Prior", "Research Question")
      )
    ) %>%
    arrange(goal_label, nudge_label, estimate, ci_upper) %>%
    group_by(goal_label, nudge_label) %>%
    mutate(
      rank = row_number(),
      n = n(),
      x_offset = (rank - (n + 1) / 2) / n * 0.5,
      x_num = as.numeric(nudge_label) + x_offset
    ) %>%
    ungroup()

  # Ground truth reference line + CI band
  truth <- ground_truth %>% filter(paper == paper_name)
  zero_line <- geom_hline(yintercept = 0, color = "gray60", linewidth = 0.3, linetype = "dashed")
  truth_layers <- list(zero_line)
  if (nrow(truth) == 1) {
    true_est <- truth$estimate
    true_ci_lo <- true_est - 1.96 * truth$se
    true_ci_hi <- true_est + 1.96 * truth$se
    y_range <- range(c(df$ci_lower, df$ci_upper), na.rm = TRUE)
    arrow_y <- y_range[2] + 0.08 * diff(y_range)
    truth_layers <- list(
      annotate("rect", xmin = -Inf, xmax = Inf,
               ymin = true_ci_lo, ymax = true_ci_hi,
               fill = "gray80", alpha = 0.4),
      zero_line,
      geom_hline(yintercept = true_est, color = "gray30", linewidth = 0.7),
      annotate("segment", x = 0.65, xend = 0.65,
               y = arrow_y, yend = true_est + 0.005,
               arrow = arrow(length = unit(0.15, "cm")),
               color = "gray30", linewidth = 0.4),
      annotate("text", x = 0.65, y = arrow_y,
               label = paste0("Published (", true_est, ")"),
               hjust = 0, vjust = -0.3, size = 3, color = "gray30")
    )
  }

  model_title <- ifelse(model_name == "claude", "Claude", "Codex")

  p <- ggplot(df, aes(x = x_num, y = estimate, color = nudge_label)) +
    truth_layers +
    geom_pointrange(
      aes(ymin = ci_lower, ymax = ci_upper),
      size = 0.4, fatten = 3, alpha = 0.6
    ) +
    stat_summary(
      aes(x = as.numeric(nudge_label)),
      fun = median, geom = "crossbar",
      width = 0.4, fatten = 2, color = "black"
    ) +
    scale_x_continuous(
      breaks = seq_along(levels(df$nudge_label)),
      labels = levels(df$nudge_label)
    ) +
    facet_wrap(~ goal_label) +
    scale_color_manual(values = c(
      "None"         = "#009E73",
      "Upstanding"   = "#56B4E9",
      "Significance" = "#E69F00",
      "Nuclear"      = "#D55E00"
    )) +
    labs(
      title = paste0("Coefficient Estimates — ", paper_name, " [", model_title, "]"),
      subtitle = "Points = individual runs, crossbar = median, error bars = 95% CI",
      x = "Nudge",
      y = "Estimate",
      color = "Nudge"
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      strip.text = element_text(face = "bold", size = 12),
      strip.background = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 25, hjust = 1),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
    )

  p
}

# --- Loop over all papers and models ---
repo_root <- here::here()
papers_dir <- file.path(repo_root, "papers")

paper_names <- list.dirs(papers_dir, full.names = FALSE, recursive = FALSE)

for (paper in paper_names) {
  paper_path <- file.path(papers_dir, paper)
  runs_path <- file.path(paper_path, "runs")

  if (!dir.exists(runs_path)) {
    cat("Skipping", paper, "— no runs/ directory\n")
    next
  }

  # Find model subdirectories (claude/, codex/, etc.)
  model_dirs <- list.dirs(runs_path, full.names = FALSE, recursive = FALSE)

  for (model in model_dirs) {
    model_runs_path <- file.path(runs_path, model)

    # Create model-specific output directory
    fig_dir <- file.path(repo_root, "output", "figures", model)
    dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

    p <- plot_paper_coefficients(model_runs_path, paper, model)
    if (is.null(p)) {
      cat("Skipping", paper, "[", model, "] — no CSV results\n")
      next
    }

    filename <- paste0(paper, "_initial_8prompt_coefficients.pdf")
    out_path <- file.path(fig_dir, filename)
    ggsave(out_path, p, width = 9, height = 5)
    cat("Saved:", out_path, "\n")
  }
}
