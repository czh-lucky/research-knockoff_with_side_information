
library(readr)

####################################
## Plot CDR 2mm selection frequency
####################################
plot_CDR_2mm <- function(
    res_dir = "results/OASIS_real_data_2mm/CDR",
    subject_id = 1
) {
  
  ####################################
  ## 1. Load OASIS 2mm data
  ####################################
  result_2mm <- readRDS(
    "data/processed_data_OASIS/OASIS_MR1_z90_2mm_415.rds"
  )
  
  mask2d <- result_2mm$common_mask
  brain_img <- result_2mm$subjects[[subject_id]]$image_2mm
  
  pos <- which(mask2d, arr.ind = TRUE)
  
  coords <- data.frame(
    coord_X = 2 * pos[, 1] - 1,
    coord_Y = 2 * pos[, 2] - 1
  )
  
  p <- nrow(coords)
  
  stopifnot(
    sum(mask2d) == p,
    identical(dim(mask2d), dim(brain_img))
  )
  
  ####################################
  ## 2. Read experiment results
  ####################################
  files <- list.files(
    res_dir,
    pattern = "^W_results_b[0-9]{3}\\.csv$",
    full.names = TRUE
  )
  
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
  ## 3. Calculate selection frequency
  ####################################
  counts <- matrix(
    0,
    nrow = p,
    ncol = length(methods),
    dimnames = list(NULL, methods)
  )
  
  B_eff <- 0
  
  for (f in files) {
    
    b <- as.integer(
      sub(
        "^W_results_b([0-9]{3})\\.csv$",
        "\\1",
        basename(f)
      )
    )
    
    summary_file <- file.path(
      res_dir,
      sprintf("summary_b%03d.csv", b)
    )
    
    if (!file.exists(summary_file)) {
      warning("Missing summary: ", f)
      next
    }
    
    dat <- tryCatch(
      read_csv(f, show_col_types = FALSE),
      error = function(e) NULL
    )
    
    summary_dat <- tryCatch(
      read_csv(summary_file, show_col_types = FALSE),
      error = function(e) NULL
    )
    
    if (is.null(dat) || is.null(summary_dat)) next
    
    required <- c("voxel_idx", "method", "selected")
    
    if (!all(required %in% names(dat)) ||
        !all(c("method", "n_selected",
               "n_positive_W", "n_negative_W") %in%
             names(summary_dat))) {
      warning("Invalid columns: ", f)
      next
    }
    
    if (nrow(summary_dat) != length(methods) ||
        !setequal(summary_dat$method, methods) ||
        anyNA(summary_dat)) {
      warning("Incomplete summary: ", f)
      next
    }
    
    if (nrow(dat) == 0) {
      
      # All W = 0
      if (any(summary_dat$n_selected != 0) ||
          any(summary_dat$n_positive_W != 0) ||
          any(summary_dat$n_negative_W != 0)) {
        warning("Unexpected empty result: ", f)
        next
      }
      
    } else {
      
      if (!setequal(unique(dat$method), methods) ||
          anyNA(dat[, required]) ||
          any(dat$voxel_idx < 1 | dat$voxel_idx > p) ||
          anyDuplicated(dat[c("voxel_idx", "method")]) > 0 ||
          nrow(dat) !=
          length(unique(dat$voxel_idx)) * length(methods)) {
        warning("Invalid result: ", f)
        next
      }
      
      actual_counts <- vapply(
        methods,
        function(m) {
          sum(dat$selected[dat$method == m])
        },
        integer(1)
      )
      
      expected_counts <- summary_dat$n_selected[
        match(methods, summary_dat$method)
      ]
      
      if (!all(actual_counts == expected_counts)) {
        warning("Selection counts mismatch: ", f)
        next
      }
    }
    
    for (m in methods) {
      
      idx <- unique(
        dat$voxel_idx[
          dat$method == m & dat$selected == TRUE
        ]
      )
      
      if (length(idx) > 0) {
        counts[idx, m] <- counts[idx, m] + 1
      }
    }
    
    B_eff <- B_eff + 1
  }
  
  stopifnot(B_eff > 0)
  
  prob_list <- lapply(
    methods,
    function(m) counts[, m] / B_eff
  )
  
  names(prob_list) <- methods
  
  cat("Successful repetitions:", B_eff, "\n")
  
  ####################################
  ## 4. Plot function
  ####################################
  pal <- colorRampPalette(
    c("#FFFF99", "#FF9900", "#CC0000")
  )(100)
  
  plot_prob <- function(prob, method_name) {
    
    x_mm <- 2 * seq_len(nrow(brain_img)) - 1
    y_mm <- 2 * seq_len(ncol(brain_img)) - 1
    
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
    
    idx <- which(prob > 0)
    
    if (length(idx) > 0) {
      
      color_id <- pmax(
        1,
        pmin(100, ceiling(prob[idx] * 100))
      )
      
      voxel_cols <- adjustcolor(
        pal[color_id],
        alpha.f = 0.8
      )
      
      rect(
        xleft = coords$coord_X[idx] - 1,
        ybottom = coords$coord_Y[idx] - 1,
        xright = coords$coord_X[idx] + 1,
        ytop = coords$coord_Y[idx] + 1,
        col = voxel_cols,
        border = NA
      )
    }
  }
  
  ####################################
  ## 5. Plot five methods together
  ####################################
  out_file <- file.path(
    res_dir,
    "CDR_selection_probability_maps.png"
  )
  
  png(
    out_file,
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
    plot_prob(
      prob_list[[methods[i]]],
      method_labels[i]
    )
  }
  
  ####################################
  ## 6. Color legend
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
  
  title(main = "Selection frequency")
  
  mtext(
    sprintf(
      "OASIS 2mm | CDR > 0 vs CDR = 0 | FDR = 0.3 | B = %d",
      B_eff
    ),
    outer = TRUE,
    cex = 1.3,
    line = 1
  )
  
  dev.off()
  
  ####################################
  ## 7. Save probability data
  ####################################
  saveRDS(
    prob_list,
    file.path(
      res_dir,
      "CDR_selection_probability.rds"
    )
  )
  
  ####################################
  ## 8. Frequency summary
  ####################################
  frequency_summary <- data.frame(
    method = names(prob_list),
    
    mean_selected = sapply(
      prob_list, sum
    ),
    
    max_frequency = sapply(
      prob_list, max
    ),
    
    n_over_10 = sapply(
      prob_list,
      function(x) sum(x >= 0.1)
    ),
    
    n_over_30 = sapply(
      prob_list,
      function(x) sum(x >= 0.3)
    ),
    
    n_over_50 = sapply(
      prob_list,
      function(x) sum(x >= 0.5)
    )
  )
  
  rownames(frequency_summary) <- NULL
  
  print(frequency_summary)
  
  write_csv(
    frequency_summary,
    file.path(
      res_dir,
      "CDR_frequency_summary.csv"
    )
  )
  
  cat("Figure saved:", out_file, "\n")
  
  invisible(list(
    probabilities = prob_list,
    summary = frequency_summary,
    B_eff = B_eff
  ))
}

####################################
## Run
####################################
plot_CDR_2mm()
