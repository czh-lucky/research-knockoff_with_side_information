target <- read.csv("config/experiments_OASIS_1mm.csv")

result <- readRDS("data/processed_data_OASIS_4mm/OASIS_MR1_z90_415_4mm.rds")
mask_2d <- result$common_mask
subject1_img <- result$subjects[[1]]$image_4mm
rm(result)

verbose <- FALSE

make_roi_mask <- function(run_id, targets = target, mask2d = mask_2d) {
  
  dims <- dim(mask2d)
  selected <- targets[targets$run_id == run_id, ]
  
  stopifnot(nrow(selected) > 0)
  
  roi <- matrix(FALSE, dims[1], dims[2])
  
  x <- 4*seq_len(dims[1]) - 2
  y <- 4*seq_len(dims[2]) - 2
  
  for (i in seq_len(nrow(selected))) {
    
    circle <- outer(
      x, y,
      function(x, y) {
        (x - selected$center_x[i])^2 +
          (y - selected$center_y[i])^2 <=
          selected$radius[i]^2
      }
    )
    
    roi <- roi | circle
  }
  roi <- roi & mask2d
  
  return(roi)
}

plot_target <- function(run_id,
                        targets = target,
                        brain_img = subject1_img,
                        brain_mask = mask_2d) {
  
  selected <- targets[targets$run_id == run_id, , drop = FALSE]
  
  stopifnot(nrow(selected) > 0)
  
  # 获取实际 ROI
  roi <- make_roi_mask(
    run_id = run_id,
    targets = targets,
    mask2d = brain_mask
  )
  
  # 显示脑图
  image(
    x = 4*seq_len(nrow(brain_img)) - 2,
    y = 4*seq_len(ncol(brain_img)) - 2,
    z = brain_img,
    col = gray.colors(256),
    asp = 1,
    xlab = "coord_X (mm)",
    ylab = "coord_Y (mm)",
    main = paste("Run", run_id)
  )
  
  # 标记实际 ROI voxel
  pos <- which(roi, arr.ind = TRUE)
  
  points(
    4 * pos[, 1] - 2,
    4 * pos[, 2] - 2,
    pch = 15,
    col = rgb(1, 0, 0, 0.35),
    cex = 0.65
  )
  
  # 绘制完整圆形边界
  symbols(
    x = selected$center_x,
    y = selected$center_y,
    circles = selected$radius,
    inches = FALSE,
    add = TRUE,
    fg = "red",
    lwd = 2
  )
  
  # 标记圆心
  points(
    selected$center_x,
    selected$center_y,
    pch = 16,
    col = "blue",
    lwd = 2,
    cex = 0.8
  )
  
  invisible(roi)
}

if (verbose){
  for (i in 1:12) {
    
    roi <- make_roi_mask(i)
    
    cat(
      "Run:", i,
      "| Number of voxels:", sum(roi),
      "\n"
    )
  }
}