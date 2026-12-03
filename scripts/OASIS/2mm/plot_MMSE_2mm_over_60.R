
#!/usr/bin/env Rscript

suppressMessages(library(readr))

####################################
## 1. Parameters
####################################
res_dir <- "results/OASIS_real_data_2mm/MMSE_over_60"

methods <- c(
  "vanilla",
  "adakn_glm",
  "adakn_gam",
  "adakn_rf",
  "adakn_em"
)

method_labels <- c(
  "Vanilla",
  "AdaKnockoff GLM",
  "AdaKnockoff GAM",
  "AdaKnockoff RF",
  "AdaKnockoff EM"
)

####################################
## 2. Load OASIS 2mm data
####################################
result <- readRDS(
  "data/processed_data_OASIS/OASIS_MR1_z90_2mm_415.rds"
)

common_mask <- result$common_mask

# MRI background
brain_img <- result$subjects[[1]]$image_2mm

# Coordinates in mm
pos <- which(common_mask, arr.ind = TRUE)

coords_2d <- data.frame(
  coord_X = 2 * pos[, 1] - 1,
  coord_Y = 2 * pos[, 2] - 1
)

p <- nrow(coords_2d)

stopifnot(
  sum(common_mask) == p,
  identical(dim(brain_img), dim(common_mask))
)

cat("Number of voxels:", p, "\n")

####################################
## 3. Read experiment results
####################################
counts <- matrix(
  0,
  nrow = p,
  ncol = length(methods),
  dimnames = list(NULL, methods)
)

B_eff <- 0
valid_b <- integer(0)
invalid_b <- integer(0)

for (b in 1:100) {
  
  w_file <- file.path(
    res_dir,
    sprintf("W_results_b%03d.csv", b)
  )
  
  summary_file <- file.path(
    res_dir,
    sprintf("summary_b%03d.csv", b)
  )
  
  # Both files must exist
  if (!file.exists(w_file) ||
      !file.exists(summary_file)) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  dat <- tryCatch(
    read_csv(w_file, show_col_types = FALSE),
    error = function(e) NULL
  )
  
  summary_dat <- tryCatch(
    read_csv(summary_file, show_col_types = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(dat) || is.null(summary_dat)) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  ##################################
  ## Check data completeness
  ##################################
  required_cols <- c(
    "voxel_idx",
    "method",
    "selected"
  )
  
  summary_cols <- c(
    "method",
    "n_selected",
    "n_positive_W",
    "n_negative_W",
    "n_zero_W"
  )
  
  if (!all(required_cols %in% names(dat)) ||
      !all(summary_cols %in% names(summary_dat))) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  if (nrow(summary_dat) != length(methods) ||
      !setequal(summary_dat$method, methods) ||
      anyDuplicated(summary_dat$method) > 0 ||
      anyNA(summary_dat[, summary_cols])) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  # All methods should share the same W
  n_pos <- summary_dat$n_positive_W[1]
  n_neg <- summary_dat$n_negative_W[1]
  n_zero <- summary_dat$n_zero_W[1]
  
  if (!all(summary_dat$n_positive_W == n_pos) ||
      !all(summary_dat$n_negative_W == n_neg) ||
      !all(summary_dat$n_zero_W == n_zero) ||
      n_pos + n_neg + n_zero != p) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  n_nonzero <- n_pos + n_neg
  
  # Each nonzero W should appear once per method
  if (nrow(dat) != n_nonzero * length(methods)) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  if (nrow(dat) > 0) {
    
    if (anyNA(dat[, required_cols]) ||
        !all(dat$method %in% methods) ||
        any(dat$voxel_idx < 1 | dat$voxel_idx > p) ||
        anyDuplicated(dat[c("voxel_idx", "method")]) > 0) {
      invalid_b <- c(invalid_b, b)
      next
    }
    
    # Every method must have the same voxel indices
    voxel_ids <- unique(dat$voxel_idx)
    
    complete_methods <- all(
      vapply(
        methods,
        function(m) {
          setequal(
            dat$voxel_idx[dat$method == m],
            voxel_ids
          )
        },
        logical(1)
      )
    )
    
    if (!complete_methods) {
      invalid_b <- c(invalid_b, b)
      next
    }
  }
  
  # Check selection counts against summary
  actual_selected <- vapply(
    methods,
    function(m) {
      sum(dat$selected[dat$method == m])
    },
    numeric(1)
  )
  
  expected_selected <- summary_dat$n_selected[
    match(methods, summary_dat$method)
  ]
  
  if (!all(actual_selected == expected_selected)) {
    invalid_b <- c(invalid_b, b)
    next
  }
  
  ##################################
  ## Count selected voxels
  ##################################
  for (m in methods) {
    
    idx <- dat$voxel_idx[
      dat$method == m & dat$selected == TRUE
    ]
    
    if (length(idx) > 0) {
      counts[idx, m] <- counts[idx, m] + 1
    }
  }
  
  B_eff <- B_eff + 1
  valid_b <- c(valid_b, b)
}

stopifnot(B_eff > 0)

cat("\n===== Experiment summary =====\n")
cat("Successful repetitions:", B_eff, "\n")

if (length(invalid_b) > 0) {
  cat("Missing or invalid runs:\n")
  print(invalid_b)
}

####################################
## 4. Calculate selection frequency
####################################
prob_list <- lapply(
  methods,
  function(m) {
    counts[, m] / B_eff
  }
)

names(prob_list) <- methods

####################################
## 5. Colors
####################################
pal <- colorRampPalette(
  c("#FFFF99", "#FF9900", "#CC0000")
)(100)

####################################
## 6. Plot function
####################################
plot_prob_2mm <- function(prob, method_name) {
  
  # Physical coordinates in mm
  x_mm <- 2 * seq_len(nrow(brain_img)) - 1
  y_mm <- 2 * seq_len(ncol(brain_img)) - 1
  
  # MRI background
  image(
    x = x_mm,
    y = y_mm,
    z = brain_img,
    col = gray.colors(256),
    asp = 1,
    xlim = range(x_mm) + c(-1, 1),
    ylim = range(y_mm) + c(-1, 1),
    xlab = "",
    ylab = "",
    main = method_name,
    useRaster = TRUE
  )
  
  # Only draw voxels with positive frequency
  idx <- which(prob > 0)
  
  if (length(idx) == 0) {
    return(invisible(NULL))
  }
  
  color_id <- pmax(
    1,
    pmin(100, ceiling(prob[idx] * 100))
  )
  
  voxel_cols <- adjustcolor(
    pal[color_id],
    alpha.f = 0.8
  )
  
  # Each voxel represents 2mm x 2mm
  rect(
    xleft = coords_2d$coord_X[idx] - 1,
    ybottom = coords_2d$coord_Y[idx] - 1,
    xright = coords_2d$coord_X[idx] + 1,
    ytop = coords_2d$coord_Y[idx] + 1,
    col = voxel_cols,
    border = NA
  )
}

####################################
## 7. Draw five selection maps
####################################
out_file <- file.path(
  res_dir,
  "MMSE_2mm_over_60_selection_probability_maps.png"
)

png(
  filename = out_file,
  width = 2100,
  height = 1400,
  res = 180
)

par(
  mfrow = c(2, 3),
  mar = c(3, 3, 3, 1.5),
  oma = c(0, 0, 3, 0)
)

for (i in seq_along(methods)) {
  
  plot_prob_2mm(
    prob = prob_list[[methods[i]]],
    method_name = method_labels[i]
  )
}

####################################
## 8. Colorbar
####################################
plot.new()

plot.window(
  xlim = c(0, 1),
  ylim = c(0, 1)
)

for (i in seq_len(100)) {
  
  rect(
    xleft = 0.25,
    ybottom = (i - 1) / 100,
    xright = 0.55,
    ytop = i / 100,
    col = pal[i],
    border = NA
  )
}

axis(
  side = 4,
  at = seq(0, 1, by = 0.2),
  labels = paste0(seq(0, 100, by = 20), "%"),
  pos = 0.55,
  las = 1
)

title(
  main = "Selection frequency"
)

mtext(
  sprintf(
    "OASIS 2mm | MMSE | FDR = 0.3 | B = %d",
    B_eff
  ),
  outer = TRUE,
  cex = 1.2,
  line = 1
)

dev.off()

####################################
## 9. Save selection probabilities
####################################
prob_file <- file.path(
  res_dir,
  "MMSE_2mm_over_60_selection_probability.rds"
)

saveRDS(
  prob_list,
  prob_file
)

####################################
## 10. Frequency summary
####################################
frequency_summary <- data.frame(
  method = methods,
  
  mean_selected = vapply(
    prob_list,
    sum,
    numeric(1)
  ),
  
  max_frequency = vapply(
    prob_list,
    max,
    numeric(1)
  ),
  
  n_over_10 = vapply(
    prob_list,
    function(x) sum(x >= 0.1),
    integer(1)
  ),
  
  n_over_30 = vapply(
    prob_list,
    function(x) sum(x >= 0.3),
    integer(1)
  ),
  
  n_over_50 = vapply(
    prob_list,
    function(x) sum(x >= 0.5),
    integer(1)
  )
)

rownames(frequency_summary) <- NULL

cat("\n===== Frequency summary =====\n")
print(frequency_summary)

summary_out <- file.path(
  res_dir,
  "MMSE_2mm_over_60_frequency_summary.csv"
)

write_csv(
  frequency_summary,
  summary_out
)

####################################
## 11. Finish
####################################
cat("\nFinished plotting MMSE 2mm results.\n")
cat("Figure:", out_file, "\n")
cat("Probabilities:", prob_file, "\n")
cat("Summary:", summary_out, "\n")
