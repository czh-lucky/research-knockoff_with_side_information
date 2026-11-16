
#!/usr/bin/env Rscript

## ==================================================
## 1. Parameters
## ==================================================

n <- 250
B <- 10
amp <- 25

alphalist <- seq(0.01, 0.30, by = 0.01)

verbose <- FALSE

settingName <- "./results/vanilla_knockoff_OASIS/amp25_n250_B10"

dir.create(
  settingName,
  recursive = TRUE,
  showWarnings = FALSE
)


## ==================================================
## 2. Libraries and sources
## ==================================================

suppressMessages(library(knockoff))
suppressMessages(library(glmnet))

source("./utils/target_generator_OASIS.R")


## ==================================================
## 3. Read data
## ==================================================

# Target configurations
target <- read.csv("config/experiments_OASIS.csv")

# MRI data
X_all <- readRDS(
  "./data/processed_data_OASIS/OASIS_X_nonAD.rds"
)

# Common mask, coordinates and one subject image
result <- readRDS(
  "./data/processed_data_OASIS/OASIS_MR1_z90_2mm_415.rds"
)

mask_2d <- result$common_mask
coords_2d <- result$coords
subject1_img <- result$subjects[[1]]$image_2mm

rm(result)

# Monte Carlo indices
MC_indices <- readRDS(
  "./data/OASIS_intermediate/Monte_Carlo/MC_indices_OASIS_nonAD_n250_B10.rds"
)

# Basic dimensions
p <- ncol(X_all)

run_ids <- sort(unique(target$run_id))

stopifnot(length(run_ids) == 12)
stopifnot(nrow(coords_2d) == p)
stopifnot(length(MC_indices) == B)
stopifnot(all(lengths(MC_indices) == n))


## ==================================================
## 4. Generate signal indices
## ==================================================

signal_info <- vector("list", length(run_ids))

names(signal_info) <- as.character(run_ids)

for (id in run_ids) {
  
  # Generate 2D ROI mask
  roi_mask <- make_roi_mask(run_id = id)
  
  # Check dimensions
  stopifnot(identical(dim(roi_mask), dim(mask_2d)))
  
  # Map ROI to feature indices
  roi_in_X <- roi_mask[
    cbind(coords_2d$coord_X, coords_2d$coord_Y)
  ]
  
  signal_idx <- which(roi_in_X)
  
  k <- length(signal_idx)
  
  if (k == 0) {
    stop("No signal voxels in run ", id)
  }
  
  # Generate beta0
  set.seed(24601)
  
  beta0 <- numeric(p)
  
  beta0[signal_idx] <- amp *
    sign(rnorm(k)) / sqrt(n)
  
  stopifnot(sum(beta0 != 0) == k)
  
  # Save signal information
  signal_info[[as.character(id)]] <- list(
    signal_idx = signal_idx,
    beta0 = beta0,
    k = k
  )
  
  cat(
    "Run:", id,
    "| Number of signals:", k,
    "\n"
  )
}


## ==================================================
## 5. Monte Carlo experiments
## ==================================================

detail_list <- list()
counter <- 1L

# Save complete W statistics
W_results <- list()

for (b in seq_len(B)) {
  
  cat("\n====================================\n")
  cat("Monte Carlo:", b, "/", B, "\n")
  cat("====================================\n")
  
  
  # --------------------------------
  # 5.1 Generate X
  # --------------------------------
  
  X_raw <- X_all[
    MC_indices[[b]],
    ,
    drop = FALSE
  ]
  
  X <- scale(X_raw)
  
  if (any(!is.finite(X))) {
    stop("Non-finite values in X!")
  }
  
  
  # --------------------------------
  # 5.2 Read Xk
  # --------------------------------
  
  xk_file <- file.path(
    "./data/OASIS_intermediate/Xk/n250_B10",
    sprintf("Xk_b%02d.rds", b)
  )
  
  if (!file.exists(xk_file)) {
    stop("Xk does not exist: ", xk_file)
  }
  
  Xk <- readRDS(xk_file)
  
  stopifnot(identical(dim(X), dim(Xk)))
  
  if (any(!is.finite(Xk))) {
    stop("Non-finite values in Xk!")
  }
  
  
  # --------------------------------
  # 5.3 Loop over 12 configurations
  # --------------------------------
  
  for (id in run_ids) {
    
    cat("Processing run:", id, "\n")
    
    info <- signal_info[[as.character(id)]]
    
    signal_idx <- info$signal_idx
    beta0 <- info$beta0
    k <- info$k
    
    
    # --------------------------------
    # 5.4 Generate Y
    # --------------------------------
    
    set.seed(b)
    
    eta <- drop(X %*% beta0)
    prob <- plogis(eta)
    
    Y <- rbinom(
      n = n,
      size = 1,
      prob = prob
    )
    
    if (length(unique(Y)) < 2) {
      stop(
        "Y contains only one class: run = ",
        id, ", b = ", b
      )
    }
    
    
    # --------------------------------
    # 5.5 Fit Lasso
    # --------------------------------
    
    set.seed(1000 + b)
    
    mdl <- cv.glmnet(
      cbind(X, Xk),
      Y,
      alpha = 1,
      family = "binomial"
    )
    
    lambda_idx <- which.min(
      abs(mdl$glmnet.fit$lambda - mdl$lambda.min)
    )
    
    beta <- as.numeric(
      mdl$glmnet.fit$beta[, lambda_idx]
    )
    
    stopifnot(length(beta) == 2 * p)
    
    
    # --------------------------------
    # 5.6 Calculate W statistics
    # --------------------------------
    
    T_orig <- abs(beta[seq_len(p)])
    
    T_knock <- abs(beta[p + seq_len(p)])
    
    W <- T_orig - T_knock
    
    # Save W statistics
    key <- sprintf("run%02d_b%02d", id, b)
    
    W_results[[key]] <- list(
      run_id = id,
      b = b,
      W = as.numeric(W),
      T_orig = as.numeric(T_orig),
      T_knock = as.numeric(T_knock),
      signal_idx = signal_idx,
      beta0 = beta0,
      k_true = k
    )
    
    # --------------------------------
    # 5.7 Evaluate different FDR levels
    # --------------------------------
    
    for (q in alphalist) {
      
      threshold <- knockoff.threshold(
        W,
        fdr = q,
        offset = 1
      )
      
      # Selected variables
      if (is.infinite(threshold)) {
        selected <- integer(0)
      } else {
        selected <- which(W >= threshold)
      }
      
      # Total discoveries
      R <- length(selected)
      
      # True discoveries
      TP <- sum(selected %in% signal_idx)
      
      # False discoveries
      FP <- R - TP
      
      # FDP
      FDP <- if (R == 0) {
        0
      } else {
        FP / R
      }
      
      # Power
      Power <- TP / k
      
      
      # Save detailed results
      detail_list[[counter]] <- data.frame(
        run_id = id,
        b = b,
        alpha = q,
        k_true = k,
        threshold = threshold,
        n_selected = R,
        n_selected_signal = TP,
        n_false_selected = FP,
        FDP = FDP,
        Power = Power
      )
      
      counter <- counter + 1L
    }
  }
}


## ==================================================
## 6. Combine detailed results
## ==================================================
# Save complete W statistics
W_output <- list(
  W_results = W_results,
  coords = coords_2d,
  run_ids = run_ids,
  n = n,
  B = B,
  amp = amp
)

saveRDS(
  W_output,
  file.path(settingName, "W_statistics.rds")
)

cat("W statistics saved successfully!\n")

detail_results <- do.call(
  rbind,
  detail_list
)

write.csv(
  detail_results,
  file.path(settingName, "FDR_power_detail.csv"),
  row.names = FALSE
)


## ==================================================
## 7. Summarize Monte Carlo results
## ==================================================

summary_results <- aggregate(
  cbind(
    FDP,
    Power,
    n_selected,
    n_selected_signal,
    n_false_selected
  ) ~ run_id + alpha,
  data = detail_results,
  FUN = mean
)

names(summary_results)[3:7] <- c(
  "FDR",
  "Power",
  "mean_selected_total",
  "mean_selected_signal",
  "mean_false_selected"
)

# Add true signal counts
signal_counts <- data.frame(
  run_id = run_ids,
  k_true = vapply(
    signal_info,
    function(x) x$k,
    numeric(1)
  )
)

summary_results <- merge(
  summary_results,
  signal_counts,
  by = "run_id"
)

summary_results <- summary_results[
  order(summary_results$run_id, summary_results$alpha),
]

write.csv(
  summary_results,
  file.path(settingName, "FDR_power_summary.csv"),
  row.names = FALSE
)

write.csv(
  signal_counts,
  file.path(settingName, "signal_counts.csv"),
  row.names = FALSE
)


# ==================================================
# 8. Plot FDR and Power curves
# ==================================================

settingName <- "./results/vanilla_knockoff_OASIS/amp25_n250_B10"

# 读取已经计算好的结果
summary_results <- read.csv(
  file.path(settingName, "FDR_power_summary.csv")
)

run_ids <- sort(unique(summary_results$run_id))

# 为12条曲线设置不同的颜色、线型和点型
colors <- hcl.colors(length(run_ids), palette = "Dark 3")

ltys <- rep(1:6, length.out = length(run_ids))

pchs <- rep(c(16, 17, 15, 18, 3, 4),
            length.out = length(run_ids))


plot_curves <- function(
    yvar,
    ylab,
    main,
    filename,
    ymax,
    diagonal = FALSE) {
  
  png(
    filename,
    width = 1400,
    height = 1000,
    res = 150
  )
  
  par(mar = c(5, 5, 4, 2))
  
  plot(
    NA,
    xlim = range(summary_results$alpha),
    ylim = c(0, ymax),
    xlab = "Target FDR level (q)",
    ylab = ylab,
    main = main
  )
  
  # FDR参考线
  if (diagonal) {
    abline(
      a = 0,
      b = 1,
      lty = 2,
      col = "gray50"
    )
  }
  
  # 绘制12条曲线
  for (j in seq_along(run_ids)) {
    
    d <- summary_results[
      summary_results$run_id == run_ids[j],
    ]
    
    d <- d[order(d$alpha), ]
    
    lines(
      d$alpha,
      d[[yvar]],
      col = colors[j],
      lty = ltys[j],
      lwd = 2
    )
    
    points(
      d$alpha,
      d[[yvar]],
      col = colors[j],
      pch = pchs[j],
      cex = 0.7
    )
  }
  
  legend(
    "topleft",
    legend = paste("Run", run_ids),
    col = colors,
    lty = ltys,
    pch = pchs,
    lwd = 2,
    cex = 0.85,
    ncol = 3,
    bg = "white"
  )
  
  dev.off()
}


# FDR curve
plot_curves(
  yvar = "FDR",
  ylab = "Empirical FDR",
  main = "FDR curves: OASIS Non-AD",
  filename = file.path(settingName, "FDR_curve.png"),
  ymax = 0.4,
  diagonal = TRUE
)

# Power curve
plot_curves(
  yvar = "Power",
  ylab = "Empirical Power",
  main = "Power curves: OASIS Non-AD",
  filename = file.path(settingName, "Power_curve.png"),
  ymax = 0.2
)


## ==================================================
## 9. Final summary
## ==================================================

cat("\n====================================\n")
cat("Experiment finished!\n")
cat("====================================\n")

cat("n:", n, "\n")
cat("B:", B, "\n")
cat("amp:", amp, "\n")
cat("Number of configurations:", length(run_ids), "\n")

cat("\nSignal counts:\n")
print(signal_counts)

cat("\nResult directory:", settingName, "\n")
