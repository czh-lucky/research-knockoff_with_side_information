
library(readr)

####################################
## 1. Load OASIS 4mm data
####################################
result_4mm <- readRDS(
  "data/processed_data_OASIS_4mm/OASIS_MR1_z90_415_4mm.rds"
)

mask2d <- result_4mm$common_mask
brain_img <- result_4mm$subjects[[1]]$image_4mm
coords <- result_4mm$coords

p <- nrow(coords)

####################################
## 2. Read CDR experiment results
####################################
res_dir <- "results/OASIS_real_data_4mm/CDR"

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
  
  dat <- read_csv(f, show_col_types = FALSE)
  
  required <- c("voxel_idx", "method", "selected")
  
  if (!all(required %in% names(dat))) {
    warning("Invalid result: ", f)
    next
  }
  
  # Check whether all five methods are present
  # Empty data means all W = 0
  if (nrow(dat) > 0 &&
      !setequal(unique(dat$method), methods)) {
    warning("Incomplete result: ", f)
    next
  }
  
  if (nrow(dat) > 0 &&
      (anyNA(dat$selected) ||
       anyNA(dat$voxel_idx) ||
       any(dat$voxel_idx < 1 | dat$voxel_idx > p))) {
    warning("Invalid result: ", f)
    next
  }
  
  for (m in methods) {
    
    idx <- unique(
      dat$voxel_idx[
        dat$method == m & dat$selected == TRUE
      ]
    )
    
    counts[idx, m] <- counts[idx, m] + 1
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

plot_prob_4mm <- function(prob, method_name) {
  
  # MRI background
  image(
    x = 4 * seq_len(nrow(brain_img)) - 2,
    y = 4 * seq_len(ncol(brain_img)) - 2,
    z = brain_img,
    col = gray.colors(256),
    asp = 1,
    xlab = "",
    ylab = "",
    main = method_name,
    useRaster = TRUE
  )
  
  # Only show voxels with positive selection probability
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
      xleft = coords$coord_X[idx] - 2,
      ybottom = coords$coord_Y[idx] - 2,
      xright = coords$coord_X[idx] + 2,
      ytop = coords$coord_Y[idx] + 2,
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
  
  plot_prob_4mm(
    prob = prob_list[[methods[i]]],
    method_name = method_labels[i]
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
    "OASIS 4mm | CDR > 0 vs CDR = 0 | FDR = 0.3 | B = %d",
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
  file.path(res_dir, "CDR_selection_probability.rds")
)

####################################
## 8. Summary
####################################
frequency_summary <- data.frame(
  method = names(prob_list),
  
  mean_selected = sapply(prob_list, sum),
  
  max_frequency = sapply(prob_list, max),
  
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

print(frequency_summary)

write.csv(
  frequency_summary,
  file.path(res_dir, "CDR_frequency_summary.csv"),
  row.names = FALSE
)

cat("Figure saved:", out_file, "\n")


