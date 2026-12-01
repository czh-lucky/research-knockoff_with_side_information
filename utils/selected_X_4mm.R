result_4mm <-readRDS("data/processed_data_OASIS_4mm/OASIS_MR1_z90_415_4mm.rds")
selected_X_4mm <- function(rej, result = result_4mm, subject_id = 1){
  mask2d <- result$common_mask
  brain_img <- result$subjects[[subject_id]]$image_4mm
  coords <- result$coords
  
  stopifnot(
    length(rej) == 0 ||
      all(rej >= 1 & rej <= nrow(coords))
  )
  
  image(
    x = 4 * seq_len(nrow(brain_img)) - 2,
    y = 4 * seq_len(ncol(brain_img)) - 2,
    z = brain_img,
    col = gray.colors(256),
    asp = 1,
    xlab = "coord_X (mm)",
    ylab = "coord_Y (mm)",
    main = paste("Knockoff discoveries:", length(rej))
  )
  
  # 标记选中的 voxel
  if (length(rej) > 0) {
    points(
      coords$coord_X[rej],
      coords$coord_Y[rej],
      pch = 15,
      col = rgb(1, 0, 0, 0.7),
      cex = 0.8
    )
  }
  
  # 恢复二维选择 mask
  selected_mask <- matrix(
    FALSE,
    nrow(mask2d),
    ncol(mask2d)
  )
  
  selected_mask[mask2d] <- seq_len(sum(mask2d)) %in% rej
  
  invisible(selected_mask)
}