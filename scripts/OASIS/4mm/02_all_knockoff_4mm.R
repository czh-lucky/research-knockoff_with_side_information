#!/usr/bin/env Rscript
## Start of problem independent section
args <- commandArgs(trailingOnly = TRUE)

id <- as.integer(args[1])
if (is.na(id) == 1) {
  id <- 10
}

ParamsRowIndex <- as.integer(args[2])
if (is.na(ParamsRowIndex) == 1) {
  ParamsRowIndex <- 1
}

####################################
## Libraries and sources
####################################
suppressMessages(library("splines"))
suppressMessages(library("knockoff"))
suppressMessages(library("dplyr"))
suppressMessages(library("corpcor"))
suppressMessages(library("glmnet"))
suppressMessages(library("MASS"))
suppressMessages(library("gam"))
suppressMessages(library("randomForest"))
suppressMessages(library("readr"))
suppressMessages(library("mgcv"))

source_gitfile <- function(filename) {
  source(sprintf("%s.R", filename))
}

file_vec <- c(
  "./utils/utils_side_information/all_other_methods",
  "./utils/utils_side_information/adaptive_knockoff",
  "./utils/utils_side_information/filter_EM",
  "./utils/utils_side_information/filter_gam",
  "./utils/utils_side_information/filter_glm",
  "./utils/utils_side_information/filter_randomForest",
  "./utils/utils_side_information/All_q_est_functions",
  "./utils/utils_side_information/accumulation_test_functions"
)

getfile <- sapply(file_vec, source_gitfile)

####################################
## Parameters
####################################
amp <- 25
alphalist <- seq(0.3, 0.01, -0.01)
all_res <- data.frame()

####################################
## Load OASIS 4mm data
####################################
result <- readRDS(
  "data/processed_data_OASIS_4mm/OASIS_MR1_z90_415_4mm.rds"
)

coords_2d <- result$coords
common_mask <- result$common_mask

rm(result)

X_all <- readRDS(
  "data/processed_data_OASIS_4mm/OASIS_X_nonAD.rds"
)

MC_indices <- readRDS(
  "data/OASIS_intermediate/Monte_Carlo/MC_indices_OASIS_nonAD_n250_B10.rds"
)

target <- read.csv(
  "config/experiments_OASIS_1mm.csv"
)

stopifnot(
  ParamsRowIndex >= 1,
  ParamsRowIndex <= length(MC_indices)
)

n <- length(MC_indices[[ParamsRowIndex]])
p <- ncol(X_all)

stopifnot(
  nrow(coords_2d) == p,
  sum(common_mask) == p
)

####################################
## Generate signals
####################################
selected <- target[
  target$run_id == id,
  ,
  drop = FALSE
]

stopifnot(nrow(selected) > 0)

# Coordinates and radius are measured in mm
roi_in_X <- rep(FALSE, p)

for (i in seq_len(nrow(selected))) {
  
  circle <- (
    (coords_2d$coord_X - selected$center_x[i])^2 +
      (coords_2d$coord_Y - selected$center_y[i])^2
  ) <= selected$radius[i]^2
  
  roi_in_X <- roi_in_X | circle
}

signal_idx <- which(roi_in_X)
k <- length(signal_idx)

stopifnot(k > 0)

cat("Run:", id, "\n")
cat("Monte Carlo:", ParamsRowIndex, "\n")
cat("Number of signals:", k, "\n")
cat("Number of variables:", p, "\n")
cat("Number of subjects:", n, "\n")

####################################
## Generate beta0
####################################
set.seed(24601)

beta0 <- numeric(p)

beta0[signal_idx] <-
  amp * sign(rnorm(k)) / sqrt(n)

y.sample <- function(X) {
  rbinom(
    nrow(X),
    1,
    plogis(drop(X %*% beta0))
  )
}

####################################
## Generating data
####################################
X_raw <- X_all[
  MC_indices[[ParamsRowIndex]],
  ,
  drop = FALSE
]

X <- scale(X_raw)

set.seed(ParamsRowIndex)
Y <- y.sample(X)

####################################
## Load 4mm knockoff variables
####################################
Xk <- readRDS(
  sprintf(
    "data/OASIS_intermediate/Xk_4mm/n250_B10/Xk_b%02d.rds",
    ParamsRowIndex
  )
)

stopifnot(
  identical(dim(X), dim(Xk)),
  all(is.finite(X)),
  all(is.finite(Xk))
)

####################################
## Calculate W statistics
####################################
mdl <- cv.glmnet(
  cbind(X, Xk),
  Y,
  alpha = 1,
  family = "binomial"
)

cvlambda <- mdl$lambda.min

lambda_idx <- which.min(
  abs(mdl$glmnet.fit$lambda - mdl$lambda.min)
)

beta <- as.numeric(
  mdl$glmnet.fit$beta[, lambda_idx]
)

T <- abs(beta[1:p])
T_tilde <- abs(beta[(p+1):(2*p)])

W <- T - T_tilde

####################################
## True signal diagnostics
####################################
cat("\n===== W diagnostics =====\n")

cat("Number of W statistics:", length(W), "\n")
cat("W > 0:", sum(W > 0), "\n")
cat("W < 0:", sum(W < 0), "\n")
cat("W = 0:", sum(W == 0), "\n")

W_signal <- W[signal_idx]

cat("\n===== True signal diagnostics =====\n")
cat("Number of true signals:", k, "\n")

cat("\nTrue signal W summary:\n")
print(summary(W_signal))

cat("\nTrue signals with W > 0:", sum(W_signal > 0), "\n")
cat("True signals with W < 0:", sum(W_signal < 0), "\n")
cat("True signals with W = 0:", sum(W_signal == 0), "\n")

cat(
  "Proportion of true signals with W > 0:",
  mean(W_signal > 0), "\n"
)

# Detailed information for true signals
signal_info <- data.frame(
  signal_idx = signal_idx,
  coord_X = coords_2d$coord_X[signal_idx],
  coord_Y = coords_2d$coord_Y[signal_idx],
  beta0 = beta0[signal_idx],
  W = W_signal
)

cat("\n===== Individual true signals =====\n")
print(signal_info)

####################################
## Utility function
####################################
count_true <- function(rejs, signal_idx) {
  vapply(
    rejs,
    function(rej) length(intersect(rej, signal_idx)),
    integer(1)
  )
}

####################################
## Vanilla knockoff
####################################
fdp <- c()
power <- c()
n_true <- c()
n_selected <- c()

for (i in alphalist) {
  
  tau <- knockoff.threshold(W, fdr = i, offset = 1)
  rej <- which(W >= tau)
  
  true_count <- sum(beta0[rej] != 0)
  selected_count <- length(rej)
  
  fdp <- c(
    fdp,
    (selected_count - true_count) / max(selected_count, 1)
  )
  
  power <- c(
    power,
    true_count / max(k, 1)
  )
  
  n_true <- c(n_true, true_count)
  n_selected <- c(n_selected, selected_count)
}

new_res <- data.frame(
  power = power,
  fdp = fdp,
  method = "vanilla",
  level = alphalist,
  n_true = n_true,
  n_selected = n_selected
)

all_res <- rbind(all_res, new_res)

####################################
## AdaKnockoff with GLM
####################################
z <- as.matrix(coords_2d)

res <- filter_glm(
  W, z,
  alpha = alphalist,
  offset = 1
)

fdp <- c()
power <- c()

for (i in seq_along(alphalist)) {
  
  if (res$nrejs[[i]] > 0) {
    
    rej <- res$rejs[[i]]
    
    fdp <- c(
      fdp,
      sum(beta0[rej] == 0) / max(length(rej), 1)
    )
    
    power <- c(
      power,
      sum(beta0[rej] != 0) / max(k, 1)
    )
    
  } else {
    fdp <- c(fdp, 0)
    power <- c(power, 0)
  }
}

new_res <- data.frame(
  power = power,
  fdp = fdp,
  method = "adakn_glm",
  level = alphalist,
  n_true = count_true(res$rejs, signal_idx),
  n_selected = res$nrejs
)

all_res <- rbind(all_res, new_res)

####################################
## AdaKnockoff with GAM
####################################
res <- filter_gam(
  W, z,
  alpha = alphalist,
  offset = 1,
  df = 5
)

fdp <- c()
power <- c()

for (i in seq_along(alphalist)) {
  
  if (res$nrejs[[i]] > 0) {
    
    rej <- res$rejs[[i]]
    
    fdp <- c(
      fdp,
      sum(beta0[rej] == 0) / max(length(rej), 1)
    )
    
    power <- c(
      power,
      sum(beta0[rej] != 0) / max(k, 1)
    )
    
  } else {
    fdp <- c(fdp, 0)
    power <- c(power, 0)
  }
}

new_res <- data.frame(
  power = power,
  fdp = fdp,
  method = "adakn_gam",
  level = alphalist,
  n_true = count_true(res$rejs, signal_idx),
  n_selected = res$nrejs
)

all_res <- rbind(all_res, new_res)

####################################
## AdaKnockoff with Random Forest
####################################
res <- filter_randomForest(
  W, z,
  alpha = alphalist,
  offset = 1
)

fdp <- c()
power <- c()

for (i in seq_along(alphalist)) {
  
  if (res$nrejs[[i]] > 0) {
    
    rej <- res$rejs[[i]]
    
    fdp <- c(
      fdp,
      sum(beta0[rej] == 0) / max(length(rej), 1)
    )
    
    power <- c(
      power,
      sum(beta0[rej] != 0) / max(k, 1)
    )
    
  } else {
    fdp <- c(fdp, 0)
    power <- c(power, 0)
  }
}

new_res <- data.frame(
  power = power,
  fdp = fdp,
  method = "adakn_rf",
  level = alphalist,
  n_true = count_true(res$rejs, signal_idx),
  n_selected = res$nrejs
)

all_res <- rbind(all_res, new_res)

####################################
## AdaKnockoff with EM algorithm
####################################
res <- filter_EM(
  W, z,
  alpha = alphalist,
  offset = 1,
  cutoff = 0
)

fdp <- c()
power <- c()

for (i in seq_along(alphalist)) {
  
  if (res$nrejs[[i]] > 0) {
    
    rej <- res$rejs[[i]]
    
    fdp <- c(
      fdp,
      sum(beta0[rej] == 0) / max(length(rej), 1)
    )
    
    power <- c(
      power,
      sum(beta0[rej] != 0) / max(k, 1)
    )
    
  } else {
    fdp <- c(fdp, 0)
    power <- c(power, 0)
  }
}

new_res <- data.frame(
  power = power,
  fdp = fdp,
  method = "adakn_em",
  level = alphalist,
  n_true = count_true(res$rejs, signal_idx),
  n_selected = res$nrejs
)

all_res <- rbind(all_res, new_res)

####################################
## Summary
####################################
all_res$n_false <- all_res$n_selected - all_res$n_true
all_res$k_true <- k

cat("\n===== Selection summary at FDR = 0.3 =====\n")

print(
  all_res[
    abs(all_res$level - 0.3) < 1e-8,
    c(
      "method",
      "k_true",
      "n_true",
      "n_selected",
      "n_false",
      "power",
      "fdp"
    )
  ],
  row.names = FALSE
)

####################################
## Save results
####################################
out_dir <- paste0(
  "results/vanilla_knockoff_OASIS_4mm/",
  "amp25_n250_B10/all_knockoffs"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

file_name <- sprintf(
  "run%02d_%02d.csv",
  id,
  ParamsRowIndex
)

out_file <- file.path(out_dir, file_name)

# Save selection results
write_csv(all_res, out_file)

# Save detailed W statistics of true signals
signal_file <- file.path(
  out_dir,
  sprintf(
    "signal_W_run%02d_%02d.csv",
    id,
    ParamsRowIndex
  )
)

write_csv(signal_info, signal_file)

cat("\nFinished:", file_name, "\n")
cat("Signal W saved:", signal_file, "\n")

