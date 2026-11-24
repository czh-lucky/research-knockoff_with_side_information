library(dplyr)
library(ggplot2)
library(readr)

####################################
## 1. Paths and config
####################################
data_dir <- "results/simulation2d"
plot_dir <- "results/simulation2d_plots_updated"

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

config <- read.csv("config/experiments_simulation_2d.csv")
config$p <- config$l^2

alpha_overall <- 0.3

methods <- c(
  "vanilla",
  "adakn_glm",
  "adakn_gam",
  "adakn_rf",
  "adakn_em"
)

####################################
## 2. Read all simulation results
####################################
files <- list.files(
  data_dir,
  pattern = "^simulation_id_[0-9]+_b_[0-9]+\\.csv$",
  full.names = TRUE
)

read_one <- function(f) {
  dat <- read.csv(f)
  
  filename <- basename(f)
  
  dat$id <- as.integer(
    sub("^simulation_id_([0-9]+)_b_([0-9]+)\\.csv$",
        "\\1", filename)
  )
  
  dat$b <- as.integer(
    sub("^simulation_id_([0-9]+)_b_([0-9]+)\\.csv$",
        "\\2", filename)
  )
  
  dat
}

all_data <- bind_rows(lapply(files, read_one))

all_data <- all_data %>%
  left_join(config, by = c("id" = "run_id")) %>%
  mutate(method = factor(method, levels = methods))

####################################
## 3. Count successful replications
####################################
rep_count <- all_data %>%
  distinct(id, l, n, b) %>%
  count(id, l, n, name = "n_rep")

print(rep_count)

write.csv(
  rep_count,
  file.path(plot_dir, "replication_counts.csv"),
  row.names = FALSE
)

####################################
## 4. Summarise mean FDR / Power
####################################
summary_data <- all_data %>%
  group_by(id, l, p, n, method, level) %>%
  summarise(
    FDR = mean(fdp, na.rm = TRUE),
    Power = mean(power, na.rm = TRUE),
    n_rep = n_distinct(b),
    .groups = "drop"
  )

write.csv(
  summary_data,
  file.path(plot_dir, "summary_results.csv"),
  row.names = FALSE
)

####################################
## 5. 补画新增的单独图片：run_id = 28:32
####################################
new_ids <- 28:32

for (this_id in new_ids) {
  
  dat <- summary_data %>%
    filter(id == this_id)
  
  if (nrow(dat) == 0) next
  
  this_l <- dat$l[1]
  this_p <- dat$p[1]
  this_n <- dat$n[1]
  this_nrep <- max(dat$n_rep)
  
  plot_title <- sprintf(
    "run_id = %d, l = %d, p = %d, n = %d, replications = %d",
    this_id, this_l, this_p, this_n, this_nrep
  )
  
  ## FDR plot
  p_fdr <- ggplot(
    dat,
    aes(x = level, y = FDR, color = method)
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "black"
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = plot_title,
      x = "Target FDR",
      y = "Empirical FDR",
      color = "Method"
    ) +
    theme_bw()
  
  ## Power plot
  p_power <- ggplot(
    dat,
    aes(x = level, y = Power, color = method)
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = plot_title,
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
  
  cat("Finished plotting new id =", this_id, "\n")
}

####################################
## 6. 重新画 n = 1000 的 overall 图（包含 17:32）
####################################
overall_1000 <- summary_data %>%
  filter(n == 1000, abs(level - alpha_overall) < 1e-8)

## FDR overall for n = 1000
p_fdr_1000 <- ggplot(
  overall_1000,
  aes(x = l, y = FDR, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_hline(
    yintercept = alpha_overall,
    linetype = "dashed"
  ) +
  scale_x_continuous(breaks = seq(30, 60, by = 2)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = sprintf(
      "FDR vs l (n = 1000, alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Empirical FDR",
    color = "Method"
  ) +
  theme_bw()

## Power overall for n = 1000
p_power_1000 <- ggplot(
  overall_1000,
  aes(x = l, y = Power, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = seq(30, 60, by = 2)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = sprintf(
      "Power vs l (n = 1000, alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Power",
    color = "Method"
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "overall_FDR_n1000.png"),
  p_fdr_1000, width = 8, height = 5, dpi = 300
)

ggsave(
  file.path(plot_dir, "overall_Power_n1000.png"),
  p_power_1000, width = 8, height = 5, dpi = 300
)

####################################
## 7. 重新画 n = 250 的 overall 图
####################################
overall_250 <- summary_data %>%
  filter(n == 250, abs(level - alpha_overall) < 1e-8)

p_fdr_250 <- ggplot(
  overall_250,
  aes(x = l, y = FDR, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_hline(
    yintercept = alpha_overall,
    linetype = "dashed"
  ) +
  scale_x_continuous(breaks = seq(15, 30, by = 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = sprintf(
      "FDR vs l (n = 250, alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Empirical FDR",
    color = "Method"
  ) +
  theme_bw()

p_power_250 <- ggplot(
  overall_250,
  aes(x = l, y = Power, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = seq(15, 30, by = 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = sprintf(
      "Power vs l (n = 250, alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Power",
    color = "Method"
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "overall_FDR_n250.png"),
  p_fdr_250, width = 8, height = 5, dpi = 300
)

ggsave(
  file.path(plot_dir, "overall_Power_n250.png"),
  p_power_250, width = 8, height = 5, dpi = 300
)

####################################
## 8. 额外画一个 combined overall（按 n 分面）
####################################
overall_all <- summary_data %>%
  filter(abs(level - alpha_overall) < 1e-8) %>%
  mutate(n = factor(n, levels = c(250, 1000)))

p_fdr_all <- ggplot(
  overall_all,
  aes(x = l, y = FDR, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_hline(
    yintercept = alpha_overall,
    linetype = "dashed"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  facet_wrap(~n, scales = "free_x") +
  labs(
    title = sprintf(
      "FDR vs l (alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Empirical FDR",
    color = "Method"
  ) +
  theme_bw()

p_power_all <- ggplot(
  overall_all,
  aes(x = l, y = Power, color = method)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  coord_cartesian(ylim = c(0, 1)) +
  facet_wrap(~n, scales = "free_x") +
  labs(
    title = sprintf(
      "Power vs l (alpha = %.2f)",
      alpha_overall
    ),
    x = "Grid size (l)",
    y = "Power",
    color = "Method"
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "overall_FDR_all.png"),
  p_fdr_all, width = 10, height = 5, dpi = 300
)

ggsave(
  file.path(plot_dir, "overall_Power_all.png"),
  p_power_all, width = 10, height = 5, dpi = 300
)

cat("All updated plots saved to:", plot_dir, "\n")