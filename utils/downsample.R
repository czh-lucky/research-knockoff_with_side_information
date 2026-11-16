# 将1mm的分辨率变成2mm
downsample_2d <- function(x, min_valid = 2) {
  
  nr <- nrow(x)
  nc <- ncol(x)
  
  stopifnot(nr %% 2 == 0, nc %% 2 == 0)
  
  nr2 <- nr / 2
  nc2 <- nc / 2
  
  result <- matrix(0, nr2, nc2)
  coverage <- matrix(0, nr2, nc2)
  
  for (i in seq_len(nr2)) {
    for (j in seq_len(nc2)) {
      
      block <- x[
        (2*i-1):(2*i),
        (2*j-1):(2*j)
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