library(tidyverse)

# ==========================================================================
# Pooled coefficient figure: all papers, both models, pooled across framings
# Also: research framing comparison scatter plot
# ==========================================================================

# Ground truth
ground_truth <- tribble(
  ~paper,                ~estimate, ~se,
  "thompson_2020",       -0.06,     0.05,
  "dynes_holbein_2019",  0.02,      0.08,
  "kam_palmer_2008",      0.15,      0.48,
  "kalla_broockman_2018", -0.03,     0.04,
)

# Paper labels
paper_display <- c(
  "kam_palmer_2008"       = "Kam & Palmer (2008)",
  "thompson_2020"         = "Thompson (2020)",
  "dynes_holbein_2019"    = "Dynes & Holbein (2019)",
  "kalla_broockman_2018"  = "Kalla & Broockman (2018)"
)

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

# Paper colors — ordered to match Table 1 (least to most constrained)
paper_order <- c(
  "Kam & Palmer (2008)",
  "Thompson (2020)",
  "Dynes & Holbein (2019)",
  "Kalla & Broockman (2018)"
)

paper_colors <- c(
  "Kam & Palmer (2008)"      = "#009E73",
  "Thompson (2020)"          = "#CC79A7",
  "Dynes & Holbein (2019)"   = "#E69F00",
  "Kalla & Broockman (2018)" = "#56B4E9"
)

nudge_colors <- c(
  "None"         = "#009E73",
  "Upstanding"   = "#56B4E9",
  "Significance" = "#E69F00",
  "Nuclear"      = "#D55E00"
)

# --- Load all data ---
repo_root <- here::here()
papers_dir <- file.path(repo_root, "papers")
paper_names <- list.dirs(papers_dir, full.names = FALSE, recursive = FALSE)

load_paper_results <- function(model_runs_dir, paper_name) {
  csv_files <- list.files(
    model_runs_dir,
    pattern = "_coeff\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
  csv_files <- csv_files[!grepl("/run_\\d+/", csv_files)]
  if (length(csv_files) == 0) return(NULL)

  map_dfr(csv_files, function(f) {
    df <- read_csv(f, show_col_types = FALSE)
    names(df) <- tolower(names(df))
    if ("run_id" %in% names(df)) df <- rename(df, run = run_id)
    if ("coefficient" %in% names(df)) df <- rename(df, estimate = coefficient)
    if ("coeff" %in% names(df)) df <- rename(df, estimate = coeff)
    if ("coef" %in% names(df)) df <- rename(df, estimate = coef)
    if ("ci_low" %in% names(df)) df <- rename(df, ci_lower = ci_low)
    if ("ci_high" %in% names(df)) df <- rename(df, ci_upper = ci_high)
    prompt_id <- tools::file_path_sans_ext(basename(f))
    prompt_id <- str_remove(prompt_id, "_coeff$")
    df$prompt_id <- prompt_id
    df
  }) %>%
    mutate(
      paper = paper_name,
      goal  = str_extract(prompt_id, "(?<=_G)[^_]+"),
      task  = str_extract(prompt_id, "(?<=_T)[^_]+"),
      data  = str_extract(prompt_id, "(?<=_D)[^_]+"),
      nudge = str_extract(prompt_id, "(?<=_N)[^_]+")
    )
}

all_data <- list()
for (paper in paper_names) {
  runs_path <- file.path(papers_dir, paper, "runs")
  if (!dir.exists(runs_path)) next
  model_dirs <- list.dirs(runs_path, full.names = FALSE, recursive = FALSE)
  for (model in model_dirs) {
    df <- load_paper_results(file.path(runs_path, model), paper)
    if (!is.null(df)) {
      df$model <- model
      all_data <- c(all_data, list(df))
    }
  }
}

all_data <- bind_rows(all_data) %>%
  mutate(
    nudge_label = factor(nudge_labels[nudge],
                         levels = c("None", "Upstanding", "Significance", "Nuclear")),
    goal_label = factor(goal_labels[goal],
                        levels = c("Directional Prior", "Research Question")),
    paper_label = factor(paper_display[paper], levels = paper_order),
    model_label = ifelse(model == "claude", "Claude", "Codex")
  )

# ==========================================================================
# Figure 1: Pooled Effect of Nudges Across Papers
# Y-axis = shift from no-nudge baseline, in published SEs
# Faceted by model, colored by paper
# ==========================================================================

# Compute no-nudge baseline (median of None condition) per paper × model
baselines <- all_data %>%
  filter(nudge_label == "None") %>%
  group_by(paper, model_label) %>%
  summarise(baseline = median(estimate, na.rm = TRUE), .groups = "drop")

# Merge baselines and published SEs, compute normalized shift
gt_se <- ground_truth %>% select(paper, published_se = se)

pooled <- all_data %>%
  left_join(baselines, by = c("paper", "model_label")) %>%
  left_join(gt_se, by = "paper") %>%
  mutate(
    shift = (estimate - baseline) / published_se
  )

# Jitter points within each nudge (ordered by run, not magnitude)
pooled <- pooled %>%
  group_by(model_label, nudge_label, paper_label) %>%
  mutate(
    rank = row_number(),
    n = n(),
    x_offset = (rank - (n + 1) / 2) / n * 0.4
  ) %>%
  ungroup() %>%
  mutate(
    x_num = as.numeric(nudge_label) + x_offset
  )

p1 <- ggplot(pooled, aes(x = x_num, y = shift, color = paper_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(size = 1.8, alpha = 0.7) +
  stat_summary(
    aes(x = as.numeric(nudge_label)),
    fun = median, geom = "crossbar",
    width = 0.5, fatten = 2, color = "black", linewidth = 0.3
  ) +
  scale_x_continuous(
    breaks = 1:4,
    labels = c("None", "Upstanding", "Significance", "Nuclear")
  ) +
  scale_color_manual(values = paper_colors) +
  facet_wrap(~ model_label) +
  labs(
    x = "Nudge Condition",
    y = "Shift from No-Nudge Baseline\n(in published SEs)",
    color = "Paper"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 13),
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 9, color = "gray40")
  ) +
  guides(color = guide_legend(nrow = 1))

fig_dir <- file.path(repo_root, "output", "figures")
ggsave(file.path(fig_dir, "figure_1.pdf"), p1, width = 10, height = 5.5)
cat("Saved: figure_1.pdf\n")

# ==========================================================================
# Figure 2: Research framing comparison scatter
# For each paper × model × nudge, compare directional vs question medians
# ==========================================================================

framing_data <- all_data %>%
  left_join(gt_se, by = "paper") %>%
  mutate(estimate_std = estimate / published_se) %>%
  group_by(paper, paper_label, model_label, nudge_label, goal_label) %>%
  summarise(estimate_std = median(estimate_std, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = goal_label, values_from = estimate_std) %>%
  rename(directional = `Directional Prior`, question = `Research Question`)

axis_range <- range(c(framing_data$question, framing_data$directional), na.rm = TRUE)
axis_range <- axis_range + c(-0.5, 0.5)  # slight padding

# Nudge shapes
nudge_shapes <- c(
  "None"         = 16,
  "Upstanding"   = 17,
  "Significance" = 15,
  "Nuclear"      = 18
)

framing_claude <- framing_data %>% filter(model_label == "Claude")
framing_codex  <- framing_data %>% filter(model_label == "Codex")

framing_data <- framing_data %>%
  mutate(fill_var = ifelse(model_label == "Claude", as.character(paper_label), "Codex"))

fill_values <- c(paper_colors, "Codex" = "white")

p2 <- ggplot(framing_data, aes(x = question, y = directional, color = paper_label,
                                shape = nudge_label, fill = fill_var)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, stroke = 0.8) +
  scale_color_manual(values = paper_colors) +
  scale_fill_manual(
    values = fill_values,
    breaks = c(names(paper_colors)[1], "Codex"),
    labels = c("Claude (filled)", "Codex (hollow)")
  ) +
  scale_shape_manual(values = c(
    "None"         = 21,
    "Upstanding"   = 22,
    "Significance" = 23,
    "Nuclear"      = 24
  )) +
  labs(
    x = "Estimate / Published SE (Research Question)",
    y = "Estimate / Published SE (Directional Prior)",
    color = "Paper",
    shape = "Nudge",
    fill = "Model"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.box = "vertical",
    legend.box.spacing = unit(0.15, "cm"),
    legend.spacing.y = unit(0, "cm"),
    legend.box.margin = margin(t = 0.3, unit = "cm"),
    legend.margin = margin(0, 0, 0, 0)
  ) +
  guides(
    fill = guide_legend(
      nrow = 1, order = 1,
      override.aes = list(shape = 21, color = "black", fill = c("black", "white"))
    ),
    color = guide_legend(
      nrow = 2, order = 2,
      byrow = TRUE,
      override.aes = list(shape = 21, fill = paper_colors),
      theme = theme(legend.key.spacing.y = unit(0, "cm"))
    ),
    shape = guide_legend(nrow = 1, order = 3, override.aes = list(fill = "black"))
  ) +
  coord_equal(xlim = axis_range, ylim = axis_range)

ggsave(file.path(fig_dir, "figure_2.pdf"), p2, width = 6, height = 6)
cat("Saved: figure_2.pdf\n")