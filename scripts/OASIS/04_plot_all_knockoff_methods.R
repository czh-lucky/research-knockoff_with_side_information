#!/usr/bin/env Rscript

####################################
## 1. Basic settings
####################################
setting_dir <- "results/vanilla_knockoff_OASIS/amp25_n250_B10"
input_dir   <- file.path(setting_dir, "all_knockoffs")
output_dir  <- file.path(setting_dir, "figures_all_methods")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

####################################
## 2. Read all result files
####################################
# 兼容 run01_01 或 run01_01.csv 两种命名
files <- list.files(
  input_dir,
  pattern = "^run[0-9]{2}_[0-9]{2}(\\.csv)?$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No result files found in: ", input_dir)
}

read_one_file <- function(f) {
  dat <- read.csv(f, stringsAsFactors = FALSE)
  
  stem <- tools::file_path_sans_ext(basename(f))
  m <- regexec("^run([0-9]{2})_([0-9]{2})$", stem)
  reg <- regmatches(stem, m)[[1]]
  
  if (length(reg) != 3) {
    stop("Filename format not recognized: ", basename(f))
  }
  
  run_id <- as.integer(reg[2])
  b      <- as.integer(reg[3])
  
  dat$run_id <- run_id
  dat$b      <- b
  
  dat
}

all_res <- do.call(
  rbind,
  lapply(files, read_one_file)
)

# 统一列名类型
all_res$run_id <- as.integer(all_res$run_id)
all_res$b      <- as.integer(all_res$b)
all_res$level  <- as.numeric(all_res$level)
all_res$fdp    <- as.numeric(all_res$fdp)
all_res$power  <- as.numeric(all_res$power)

####################################
## 3. Average over Monte Carlo replicates
####################################
summary_res <- aggregate(
  cbind(fdp, power) ~ run_id + method + level,
  data = all_res,
  FUN = mean
)

####################################
## 4. Load target plotting functions
####################################
# 这个文件里已经定义了：
# - target
# - mask_2d
# - subject1_img
# - make_roi_mask()
# - plot_target()
source("./utils/target_generator_OASIS.R")

####################################
## 5. Plotting setup
####################################
location_groups <- list(
  Location_1 = c(1, 2, 3),
  Location_2 = c(4, 5, 6),
  Location_3 = c(7, 8, 9),
  Location_4 = c(10, 11, 12)
)

location_labels <- c(
  Location_1 = "Location 1: center = (50, 40)",
  Location_2 = "Location 2: center = (31, 74)",
  Location_3 = "Location 3: center = (46, 85)",
  Location_4 = "Location 4: centers = (35,45) & (65,55)"
)

method_order <- c(
  "vanilla",
  "adakn_glm",
  "adakn_gam",
  "adakn_rf",
  "adakn_em"
)

method_labels <- c(
  vanilla   = "Vanilla",
  adakn_glm = "AdaK-GLM",
  adakn_gam = "AdaK-GAM",
  adakn_rf  = "AdaK-RF",
  adakn_em  = "AdaK-EM"
)

method_cols <- c(
  vanilla   = "black",
  adakn_glm = "steelblue4",
  adakn_gam = "firebrick3",
  adakn_rf  = "darkgreen",
  adakn_em  = "purple4"
)

method_ltys <- c(
  vanilla   = 1,
  adakn_glm = 2,
  adakn_gam = 3,
  adakn_rf  = 4,
  adakn_em  = 5
)

method_pchs <- c(
  vanilla   = 16,
  adakn_glm = 17,
  adakn_gam = 15,
  adakn_rf  = 18,
  adakn_em  = 3
)

radius_cols <- c("red", "blue", "darkgreen")
radius_fills <- c(
  rgb(1, 0, 0, 0.25),
  rgb(0, 0, 1, 0.25),
  rgb(0, 0.6, 0, 0.25)
)

####################################
## 6. Helper: target plot for one location
####################################
plot_location_target <- function(run_ids,
                                 brain_img = subject1_img,
                                 main = "Target regions") {
  
  image(
    x = seq_len(nrow(brain_img)),
    y = seq_len(ncol(brain_img)),
    z = brain_img,
    col = gray.colors(256),
    asp = 1,
    xlab = "coord_X",
    ylab = "coord_Y",
    main = main
  )
  
  radius_text <- character(length(run_ids))
  
  for (j in seq_along(run_ids)) {
    rid <- run_ids[j]
    
    roi <- make_roi_mask(run_id = rid)
    pos <- which(roi, arr.ind = TRUE)
    
    points(
      pos[, 1],
      pos[, 2],
      pch = 15,
      col = radius_fills[j],
      cex = 0.55
    )
    
    selected <- target[target$run_id == rid, , drop = FALSE]
    
    symbols(
      x = selected$center_x,
      y = selected$center_y,
      circles = selected$radius,
      inches = FALSE,
      add = TRUE,
      fg = radius_cols[j],
      lwd = 2
    )
    
    points(
      selected$center_x,
      selected$center_y,
      pch = 16,
      col = radius_cols[j],
      cex = 0.7
    )
    
    radius_text[j] <- paste0("r = ", unique(selected$radius))
  }
  
  legend(
    "topright",
    legend = radius_text,
    col = radius_cols,
    pch = 16,
    lty = 1,
    lwd = 2,
    bty = "n",
    cex = 0.9
  )
}

####################################
## 7. Helper: one metric plot for one run
####################################
plot_metric_run <- function(run_id,
                            metric = c("fdp", "power"),
                            ylab,
                            ymax,
                            show_legend = FALSE,
                            diagonal = FALSE) {
  
  metric <- match.arg(metric)
  
  d <- summary_res[summary_res$run_id == run_id, , drop = FALSE]
  
  if (nrow(d) == 0) {
    plot.new()
    title(main = paste("No data for run", run_id))
    return(invisible(NULL))
  }
  
  d$method <- factor(d$method, levels = method_order)
  
  radius_val <- unique(target$radius[target$run_id == run_id])
  
  plot(
    NA,
    xlim = range(d$level),
    ylim = c(0, ymax),
    xlab = "Target FDR level (q)",
    ylab = ylab,
    main = paste0("Run ", run_id, " (r = ", radius_val, ")")
  )
  
  if (diagonal) {
    abline(a = 0, b = 1, lty = 2, col = "gray50")
  }
  
  for (m in method_order) {
    dm <- d[d$method == m, , drop = FALSE]
    dm <- dm[order(dm$level), ]
    
    lines(
      dm$level,
      dm[[metric]],
      type = "b",
      col = method_cols[m],
      lty = method_ltys[m],
      pch = method_pchs[m],
      lwd = 2,
      cex = 0.75
    )
  }
  
  if (show_legend) {
    legend(
      "topleft",
      legend = method_labels[method_order],
      col = method_cols[method_order],
      lty = method_ltys[method_order],
      pch = method_pchs[method_order],
      lwd = 2,
      cex = 0.85,
      bg = "white"
    )
  }
}

####################################
## 8. Main plotting function
####################################
plot_location_figure <- function(location_name,
                                 run_ids,
                                 metric = c("fdp", "power")) {
  
  metric <- match.arg(metric)
  
  if (metric == "fdp") {
    ylab <- "Empirical FDR"
    ymax <- 0.4
    diagonal <- TRUE
    file_name <- paste0(location_name, "_FDR.png")
    main_title <- paste0(location_labels[location_name], " : FDR")
  } else {
    ylab <- "Empirical Power"
    ymax <- 0.3
    diagonal <- FALSE
    file_name <- paste0(location_name, "_Power.png")
    main_title <- paste0(location_labels[location_name], " : Power")
  }
  
  png(
    filename = file.path(output_dir, file_name),
    width = 1600,
    height = 1200,
    res = 150
  )
  
  par(
    mfrow = c(2, 2),
    mar = c(4, 4, 3, 1),
    oma = c(0, 0, 3, 0)
  )
  
  # Panel 1: target image
  plot_location_target(
    run_ids = run_ids,
    main = "Target regions"
  )
  
  # Panels 2-4: r = 4, 5, 6
  for (j in seq_along(run_ids)) {
    plot_metric_run(
      run_id = run_ids[j],
      metric = metric,
      ylab = ylab,
      ymax = ymax,
      show_legend = (j == 1),
      diagonal = diagonal
    )
  }
  
  mtext(
    main_title,
    outer = TRUE,
    cex = 1.4,
    font = 2
  )
  
  dev.off()
  
  cat("Saved:", file.path(output_dir, file_name), "\n")
}

####################################
## 9. Draw all figures
####################################
for (loc in names(location_groups)) {
  
  run_ids <- location_groups[[loc]]
  
  # FDR
  plot_location_figure(
    location_name = loc,
    run_ids = run_ids,
    metric = "fdp"
  )
  
  # Power
  plot_location_figure(
    location_name = loc,
    run_ids = run_ids,
    metric = "power"
  )
}

cat("\nAll figures are saved in:\n", output_dir, "\n")