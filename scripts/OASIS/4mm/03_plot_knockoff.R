
library(dplyr)
library(ggplot2)
library(readr)

####################################
## 1. Parameters and paths
####################################
data_dir <- "results/vanilla_knockoff_OASIS_4mm/amp25_n250_B10/all_knockoffs"
plot_dir <- "results/vanilla_knockoff_OASIS_4mm/amp25_n250_B10/plots"

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

alpha_overall <- 0.3

methods <- c(
  "vanilla",
  "adakn_glm",
  "adakn_gam",
  "adakn_rf",
  "adakn_em"
)

target <- read.csv("config/experiments_OASIS_1mm.csv")

roi_info <- target %>%
  distinct(run_id, radius) %>%
  mutate(
    roi_group = factor(
      (run_id - 1) %/% 4 + 1,
      levels = 1:4,
      labels = c(
        "ROI 1: (99,79)",
        "ROI 2: (61,147)",
        "ROI 3: (91,169)",
        "ROI 4: Two circles"
      )
    )
  )

####################################
## 2. Read successful experiments
####################################
files <- list.files(
  data_dir,
  pattern = "^run[0-9]{2}_[0-9]{2}\\.csv$",
  full.names = TRUE
)

read_one <- function(f) {
  
  dat <- tryCatch(
    read_csv(f, show_col_types = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(dat)) return(NULL)
  
  required <- c(
    "power", "fdp", "method", "level",
    "n_true", "n_selected", "k_true"
  )
  
  # Only accept complete results containing all 5 methods
  if (!all(required %in% names(dat))) return(NULL)
  
  if (nrow(dat) != 150 ||
      !setequal(dat$method, methods) ||
      any(table(dat$method) != 30) ||
      anyNA(dat[, required])) {
    return(NULL)
  }
  
  filename <- basename(f)
  
  id <- as.integer(
    sub("^run([0-9]+)_([0-9]+)\\.csv$",
        "\\1", filename)
  )
  
  b <- as.integer(
    sub("^run([0-9]+)_([0-9]+)\\.csv$",
        "\\2", filename)
  )
  
  dat$id <- id
  dat$b <- b
  
  return(dat)
}

data_list <- lapply(files, read_one)

valid <- !vapply(data_list, is.null, logical(1))

cat("Successful files:", sum(valid), "\n")
cat("Skipped files:", sum(!valid), "\n")

if (!any(valid)) stop("No valid CSV files found.")

all_data <- bind_rows(data_list[valid]) %>%
  filter(id %in% 1:16) %>%
  left_join(roi_info, by = c("id" = "run_id")) %>%
  mutate(method = factor(method, levels = methods))

####################################
## 3. Replication counts
####################################
rep_count <- all_data %>%
  distinct(id, radius, b) %>%
  count(id, radius, name = "n_rep") %>%
  arrange(id)

print(rep_count)

####################################
## 4. Summary statistics
####################################
summary_data <- all_data %>%
  group_by(id, roi_group, radius, method, level) %>%
  summarise(
    FDR = mean(fdp),
    Power = mean(power),
    n_true = mean(n_true),
    n_selected = mean(n_selected),
    k_true = first(k_true),
    n_rep = n_distinct(b),
    .groups = "drop"
  )

####################################
## 5. Individual FDR / Power plots
####################################
for (this_id in sort(unique(summary_data$id))) {
  
  dat <- summary_data %>%
    filter(id == this_id)
  
  title_text <- sprintf(
    "Run %d | Radius = %d mm | Replications = %d",
    this_id, dat$radius[1], dat$n_rep[1]
  )
  
  # FDR
  p_fdr <- ggplot(
    dat,
    aes(x = level, y = FDR, color = method)
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    geom_abline(
      slope = 1, intercept = 0,
      linetype = "dashed"
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = title_text,
      x = "Target FDR",
      y = "Empirical FDR",
      color = "Method"
    ) +
    theme_bw()
  
  # Power
  p_power <- ggplot(
    dat,
    aes(x = level, y = Power, color = method)
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = title_text,
      x = "Target FDR",
      y = "Power",
      color = "Method"
    ) +
    theme_bw()
  
  ggsave(
    file.path(plot_dir, sprintf("id_%02d_FDR.png", this_id)),
    p_fdr, width = 7, height = 5, dpi = 300
  )
  
  ggsave(
    file.path(plot_dir, sprintf("id_%02d_Power.png", this_id)),
    p_power, width = 7, height = 5, dpi = 300
  )
}

####################################
## 6. Overall plots at alpha = 0.3
####################################
overall_data <- summary_data %>%
  filter(abs(level - alpha_overall) < 1e-8)

plot_overall <- function(metric, y_label, filename) {
  
  p <- ggplot(
    overall_data,
    aes(
      x = radius,
      y = .data[[metric]],
      color = method,
      group = method
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    facet_wrap(~roi_group, ncol = 2) +
    scale_x_continuous(breaks = c(8, 10, 12, 14)) +
    labs(
      title = sprintf(
        "%s (n = 250, alpha = %.2f)",
        y_label, alpha_overall
      ),
      x = "ROI radius (mm)",
      y = y_label,
      color = "Method"
    ) +
    theme_bw()
  
  if (metric == "FDR") {
    p <- p +
      geom_hline(
        yintercept = alpha_overall,
        linetype = "dashed"
      ) +
      coord_cartesian(ylim = c(0, 1))
  }
  
  if (metric == "Power") {
    p <- p + coord_cartesian(ylim = c(0, 1))
  }
  
  ggsave(
    file.path(plot_dir, filename),
    p, width = 11, height = 7, dpi = 300
  )
}

plot_overall(
  "FDR", "Empirical FDR",
  "overall_FDR.png"
)

plot_overall(
  "Power", "Power",
  "overall_Power.png"
)

plot_overall(
  "n_true", "Average true discoveries",
  "overall_n_true.png"
)

####################################
## 7. Number of true signals
####################################
signal_counts <- summary_data %>%
  distinct(id, roi_group, radius, k_true)

p_k <- ggplot(
  signal_counts,
  aes(x = radius, y = k_true, group = roi_group)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~roi_group, ncol = 2) +
  scale_x_continuous(breaks = c(8, 10, 12, 14)) +
  labs(
    title = "Number of true signals",
    x = "ROI radius (mm)",
    y = "Number of true signals (k)"
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "overall_signal_count.png"),
  p_k, width = 10, height = 7, dpi = 300
)

####################################
## 8. Save summary tables
####################################
write_csv(
  summary_data,
  file.path(plot_dir, "summary_results.csv")
)

write_csv(
  rep_count,
  file.path(plot_dir, "replication_counts.csv")
)

cat("Finished plotting.\n")
cat("Figures saved to:", plot_dir, "\n")
