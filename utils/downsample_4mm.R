# 将1mm的分辨率变成4mm
downsample_2d_4mm <- function(x, min_valid = 8) {
  
  nr <- nrow(x)
  nc <- ncol(x)
  
  stopifnot(nr %% 4 == 0, nc %% 4 == 0)
  
  nr4 <- nr %/% 4
  nc4 <- nc %/% 4
  
  result <- matrix(0, nr4, nc4)
  coverage <- matrix(0, nr4, nc4)
  
  for (i in seq_len(nr4)) {
    for (j in seq_len(nc4)) {
      
      block <- x[
        (4*i-3):(4*i),
        (4*j-3):(4*j)
      ]
      
      valid <- is.finite(block) & block != 0
      
      k <- sum(valid)
      
      coverage[i, j] <- k
      
      if (k >= min_valid) {
        result[i, j] <- mean(block[valid])
      }
    }
  }
  
  list(
    image = result,
    coverage = coverage,
    mask = coverage >= min_valid
  )
}