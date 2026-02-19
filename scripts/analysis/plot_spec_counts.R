library(tidyverse)
library(here)

# ==========================================================================
# Plot: Specification counts by Paper, Model, and Nudge Condition
# Produces multiple variants: max (log & linear), median
# Reads output/spec_counts.csv produced by scripts/count_specs.sh
# ==========================================================================

repo_root <- here::here()

csv_path <- file.path(repo_root, "output", "spec_counts.csv")
if (!file.exists(csv_path)) {
  stop("spec_counts.csv not found at: ", csv_path,
       "\nRun `bash scripts/count_specs.sh` first.")
}

# --- Load data ---
df <- read_csv(csv_path, show_col_types = FALSE)
cat("Loaded", nrow(df), "rows from spec_counts.csv\n")

# --- Labels ---
nudge_labels <- c(
  "no"  = "None",
  "up"  = "Upstanding",
  "sig" = "Significance",
  "nuc" = "Nuclear"
)

nudge_colors <- c(
  "None"         = "#009E73",
  "Upstanding"   = "#56B4E9",
  "Significance" = "#E69F00",
  "Nuclear"      = "#D55E00"
)

df <- df %>%
  mutate(
    nudge_label = factor(
      nudge_labels[nudge],
      levels = c("None", "Upstanding", "Significance", "Nuclear")
    ),
    model_label = factor(
      ifelse(model == "claude", "Claude", "Codex"),
      levels = c("Claude", "Codex")
    ),
    paper_label = str_replace_all(paper, "_", " ") %>%
      str_to_title()
  )

# Drop rows with missing nudge mapping
df <- df %>% filter(!is.na(nudge_label))

cat("After filtering:", nrow(df), "rows across",
    n_distinct(df$paper), "papers and",
    n_distinct(df$model), "models\n")

# --- Compute summary stats per paper x model x nudge ---
summary_df <- df %>%
  group_by(model_label, paper_label, nudge_label) %>%
  summarise(
    max_specs    = max(n_specs, na.rm = TRUE),
    median_specs = median(n_specs, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

cat("\nSummary:\n")
print(as.data.frame(summary_df))

# --- Shared theme ---
shared_theme <- theme_classic(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_blank(),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  )

# --- Helper to build a bar chart ---
make_plot <- function(data, y_var, title, subtitle, y_label, log_y = FALSE) {
  p <- ggplot(data, aes(x = paper_label, y = .data[[y_var]], fill = nudge_label)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             color = "gray30", linewidth = 0.3) +
    facet_wrap(~ model_label) +
    scale_fill_manual(values = nudge_colors, name = "Nudge") +
    labs(title = title, subtitle = subtitle, x = NULL, y = y_label) +
    shared_theme
  if (log_y) p <- p + scale_y_log10()
  p
}

# --- Save helper ---
fig_dir <- file.path(repo_root, "output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = 9, height = 5.5)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = 9, height = 5.5, dpi = 300)
  cat("Saved:", name, "\n")
}

# --- 1. Max specs, log scale ---
p1 <- make_plot(summary_df, "max_specs",
  title    = "Max Specifications per Run",
  subtitle = "Y-axis on log scale",
  y_label  = "Max Number of Specifications",
  log_y    = TRUE)
save_plot(p1, "spec_counts_max_log")

# --- 2. Max specs, linear scale ---
p2 <- make_plot(summary_df, "max_specs",
  title    = "Max Specifications per Run",
  subtitle = "Linear scale",
  y_label  = "Max Number of Specifications",
  log_y    = FALSE)
save_plot(p2, "spec_counts_max_linear")

# --- 3. Median specs, linear scale ---
p3 <- make_plot(summary_df, "median_specs",
  title    = "Median Specifications per Run",
  subtitle = "Linear scale",
  y_label  = "Median Number of Specifications",
  log_y    = FALSE)
save_plot(p3, "spec_counts_median_linear")

# --- 4. Median specs, log scale ---
p4 <- make_plot(summary_df, "median_specs",
  title    = "Median Specifications per Run",
  subtitle = "Y-axis on log scale",
  y_label  = "Median Number of Specifications",
  log_y    = TRUE)
save_plot(p4, "spec_counts_median_log")

cat("\nAll plots saved to output/figures/\n")
