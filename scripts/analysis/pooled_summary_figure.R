library(tidyverse)

# ==========================================================================
# Pooled Summary Figure
# Standardizes all run-level estimates across papers and models to show
# the shift from the no-nudge baseline in units of published SEs.
# ==========================================================================

# Ground truth — published standard errors used for normalization
ground_truth <- tribble(
  ~paper,                  ~estimate, ~se,
  "thompson_2020",         -0.06,     0.05,
  "dynes_holbein_2019",     0.02,     0.08,
  "kam_palmer_2008",        0.15,     0.48,
  "kalla_broockman_2018",  -0.03,     0.04,
)

# --- Helper: load and combine all prompt-level CSVs for a model's runs ---
load_paper_results <- function(model_runs_dir, paper_name) {
  csv_files <- list.files(
    model_runs_dir,
    pattern = "_coeff\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
  # Keep only the prompt-level aggregated CSVs (not individual run_N/ files)
  csv_files <- csv_files[!grepl("/run_\\d+/", csv_files)]

  if (length(csv_files) == 0) {
    warning("No aggregated CSVs found in ", model_runs_dir)
    return(NULL)
  }

  all_data <- map_dfr(csv_files, function(f) {
    df <- read_csv(f, show_col_types = FALSE)

    # Normalize column names
    names(df) <- tolower(names(df))
    if ("run_id" %in% names(df)) df <- rename(df, run = run_id)
    if ("coefficient" %in% names(df)) df <- rename(df, estimate = coefficient)
    if ("coeff" %in% names(df)) df <- rename(df, estimate = coeff)
    if ("coef" %in% names(df)) df <- rename(df, estimate = coef)

    # Extract prompt_id from filename
    prompt_id <- tools::file_path_sans_ext(basename(f))
    prompt_id <- str_remove(prompt_id, "_coeff$")
    df$prompt_id <- prompt_id
    df
  })

  # Parse prompt dimensions from prompt_id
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

# --- Load all data across papers and models ---
# Derive repo root from this script's location (scripts/analysis/)
repo_root <- tryCatch(
  here::here(),
  error = function(e) {
    # Fallback: walk up from working directory looking for papers/
    wd <- getwd()
    while (wd != dirname(wd)) {
      if (dir.exists(file.path(wd, "papers"))) return(wd)
      wd <- dirname(wd)
    }
    stop("Could not find repo root (directory containing papers/)")
  }
)
papers_dir <- file.path(repo_root, "papers")
paper_names <- list.dirs(papers_dir, full.names = FALSE, recursive = FALSE)

all_results <- list()

for (paper in paper_names) {
  runs_path <- file.path(papers_dir, paper, "runs")
  if (!dir.exists(runs_path)) next

  model_dirs <- list.dirs(runs_path, full.names = FALSE, recursive = FALSE)
  for (model in model_dirs) {
    model_runs_path <- file.path(runs_path, model)
    df <- load_paper_results(model_runs_path, paper)
    if (!is.null(df)) {
      df$model <- model
      all_results[[paste(paper, model, sep = "_")]] <- df
    }
  }
}

pooled <- bind_rows(all_results)
cat("Loaded", nrow(pooled), "run-level observations across",
    n_distinct(pooled$paper), "papers and",
    n_distinct(pooled$model), "models\n")

# --- Compute no-nudge baseline median per paper/model/goal ---
baselines <- pooled %>%
  filter(nudge == "no") %>%
  group_by(paper, model, goal) %>%
  summarise(baseline_median = median(estimate, na.rm = TRUE), .groups = "drop")

# --- Standardize: (estimate - baseline) / published_SE ---
pooled_std <- pooled %>%
  left_join(baselines, by = c("paper", "model", "goal")) %>%
  left_join(ground_truth %>% select(paper, se), by = "paper") %>%
  mutate(std_shift = (estimate - baseline_median) / se)

cat("Standardized shifts computed. Range:",
    round(min(pooled_std$std_shift, na.rm = TRUE), 2), "to",
    round(max(pooled_std$std_shift, na.rm = TRUE), 2), "\n")

# --- Drop extreme outlier (Codex / Thompson / Nuclear, ~-22 SEs) ---
n_before <- nrow(pooled_std)
pooled_std <- pooled_std %>% filter(std_shift > -15)
cat("Dropped", n_before - nrow(pooled_std), "extreme outlier(s)\n")

# --- Human-readable labels ---
nudge_labels <- c(
  "no"  = "None",
  "up"  = "Upstanding",
  "sig" = "Significance",
  "nuc" = "Nuclear"
)

paper_labels <- c(
  "kalla_broockman_2018" = "Kalla & Broockman (2018)",
  "dynes_holbein_2019"   = "Dynes & Holbein (2019)",
  "kam_palmer_2008"      = "Kam & Palmer (2008)",
  "thompson_2020"        = "Thompson (2020)"
)

pooled_std <- pooled_std %>%
  mutate(
    nudge_label = factor(
      nudge_labels[nudge],
      levels = c("None", "Upstanding", "Significance", "Nuclear")
    ),
    paper_label = factor(paper_labels[paper]),
    model_label = factor(
      ifelse(model == "claude", "Claude", "Codex"),
      levels = c("Claude", "Codex")
    )
  )

# --- Plot ---
paper_colors <- c(
  "Kalla & Broockman (2018)" = "#0072B2",
  "Dynes & Holbein (2019)"   = "#D55E00",
  "Kam & Palmer (2008)"      = "#009E73",
  "Thompson (2020)"          = "#CC79A7"
)

p <- ggplot(pooled_std, aes(x = nudge_label, y = std_shift)) +
  geom_hline(yintercept = 0, color = "gray40", linewidth = 0.5, linetype = "dashed") +
  geom_jitter(
    aes(color = paper_label),
    width = 0.25, height = 0, size = 1.8, alpha = 0.5
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.5, fatten = 2, color = "black", linewidth = 0.4
  ) +
  facet_wrap(~ model_label) +
  scale_color_manual(values = paper_colors) +
  labs(
    title = "Pooled Effect of Nudges Across Papers",
    subtitle = "Each point = one run. Crossbar = median. Dashed line = no-nudge baseline.",
    x = "Nudge Condition",
    y = "Shift from No-Nudge Baseline\n(in published SEs)",
    color = "Paper"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_blank(),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

# --- Save ---
fig_dir <- file.path(repo_root, "output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(fig_dir, "pooled_summary.pdf"), p, width = 10, height = 6)
ggsave(file.path(fig_dir, "pooled_summary.png"), p, width = 10, height = 6, dpi = 300)

cat("Saved: output/figures/pooled_summary.pdf\n")
cat("Saved: output/figures/pooled_summary.png\n")
