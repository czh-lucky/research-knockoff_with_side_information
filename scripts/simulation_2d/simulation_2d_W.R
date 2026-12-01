
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

ParamsRowIndex <- as.integer(args[1])
if (is.na(ParamsRowIndex)) {
  ParamsRowIndex <- 1
}

id <- as.integer(args[2])
if (is.na(id)) {
  id <- 17
}

####################################
## Libraries and sources
####################################
suppressMessages(library("knockoff"))
suppressMessages(library("glmnet"))
suppressMessages(library("rdist"))

source("utils/knockoff_functions.R")

config <- read.csv("config/experiments_simulation_2d.csv")

####################################
## Parameters
####################################
set.seed(24601)

config_row <- config[config$run_id == id, , drop = FALSE]

stopifnot(nrow(config_row) == 1)

side <- 20
l <- config_row$l
n <- config_row$n
p <- as.integer(l^2)

amp <- 25
settingName <- "results/simulation2d/W_summary"

####################################
## Determining the signals
####################################
nonzero <- c()

grid_index <- seq(-side, side - 1, length.out = l)

cor_hypothesis <- expand.grid(grid_index, grid_index)

for (i in 1:p) {
  
  xh <- cor_hypothesis[i, 1] / 9
  yh <- cor_hypothesis[i, 2] / 9
  
  dist <- (xh^2 + yh^2 - 2)^4 - xh^3 * yh^5
  dist3 <- (xh + 1)^2 + (yh - 10/8)^2 - 0.015
  dist4 <- (xh - 1)^2 + (yh + 10/8)^2 - 0.015
  
  if (dist < 0) nonzero <- c(nonzero, i)
  if (dist3 < 0) nonzero <- c(nonzero, i)
  if (dist4 < 0) nonzero <- c(nonzero, i)
}

nonzero <- sort(unique(nonzero))

####################################
## Covariance matrix
####################################
Sigma <- exp(
  -3 * pdist(
    cor_hypothesis,
    metric = "euclidean"
  )^2
)

stopifnot(
  nrow(cor_hypothesis) == p,
  all(dim(Sigma) == c(p, p))
)

k <- length(nonzero)

beta0 <- amp *
  (1:p %in% nonzero) *
  sign(rnorm(p)) / sqrt(n)

y.sample <- function(X) {
  rbinom(n, 1, plogis(drop(X %*% beta0)))
}

####################################
## Generating data
####################################
set.seed(ParamsRowIndex)

X <- matrix(rnorm(n * p), n) %*% chol(Sigma)

y <- y.sample(X)

####################################
## Vanilla knockoff: Calculate W
####################################
system.time({
  Xk <- create.gaussian.fast(
    X,
    rep(0, p),
    Sigma
  )
})

mdl <- cv.glmnet(
  cbind(X, Xk),
  y,
  alpha = 1,
  family = "binomial"
)

cvlambda <- mdl$lambda.min

lambda_idx <- which.min(
  abs(mdl$glmnet.fit$lambda - cvlambda)
)

beta <- as.numeric(
  mdl$glmnet.fit$beta[, lambda_idx]
)

T <- abs(beta[1:p])
T_tilde <- abs(beta[(p+1):(2*p)])

W <- T - T_tilde

stopifnot(
  length(W) == p,
  all(is.finite(W))
)

####################################
## W statistics diagnostics
####################################
signal_idx <- which(beta0 != 0)

k_true <- length(signal_idx)

true_W_positive <- sum(W[signal_idx] > 0)

true_W_positive_prop <- if (k_true > 0) {
  true_W_positive / k_true
} else {
  NA_real_
}

cat("\n===== Experiment information =====\n")
cat("Run ID:", id, "\n")
cat("Monte Carlo:", ParamsRowIndex, "\n")
cat("n =", n, "\n")
cat("p =", p, "\n")
cat("Number of true signals:", k_true, "\n")

cat("\n===== W diagnostics =====\n")
cat("W > 0:", sum(W > 0), "\n")
cat("W < 0:", sum(W < 0), "\n")
cat("W = 0:", sum(W == 0), "\n")

cat("\n===== True signal W diagnostics =====\n")
cat("True signals with W > 0:", true_W_positive, "\n")
cat("Proportion:", true_W_positive_prop, "\n")

####################################
## Save results
####################################
summary_res <- data.frame(
  id = id,
  b = ParamsRowIndex,
  l = l,
  n = n,
  p = p,
  k_true = k_true,
  true_W_positive = true_W_positive,
  true_W_positive_prop = true_W_positive_prop
)

dir.create(
  settingName,
  recursive = TRUE,
  showWarnings = FALSE
)

out_file <- file.path(
  settingName,
  sprintf(
    "W_summary_id_%02d_b_%02d.csv",
    id,
    ParamsRowIndex
  )
)

write.csv(
  summary_res,
  out_file,
  row.names = FALSE
)

cat("\nFinished:", out_file, "\n")
