#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

ParamsRowIndex <- as.integer(args[1])
if (is.na(ParamsRowIndex)) {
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
source("utils/knockoff_functions.R")

####################################
## Parameters
####################################
alpha <- 0.3

all_res <- data.frame(
  b = integer(),
  voxel_idx = integer(),
  coord_X = numeric(),
  coord_Y = numeric(),
  W = numeric(),
  W_sign = character(),
  method = character(),
  level = numeric(),
  selected = logical()
)

####################################
## Load OASIS 2mm data
####################################
result <- readRDS(
  "data/processed_data_OASIS/OASIS_MR1_z90_2mm_415.rds"
)

common_mask <- result$common_mask
metadata <- result$metadata

X_all <- readRDS(
  "data/processed_data_OASIS/OASIS_X_415.rds"
)

stopifnot(
  "MMSE" %in% names(metadata),
  nrow(X_all) == nrow(metadata),
  ncol(X_all) == sum(common_mask)
)

# Check subject alignment if IDs are available
if (!is.null(rownames(X_all)) &&
    "ID" %in% names(metadata)) {
  stopifnot(
    all(rownames(X_all) == as.character(metadata$ID))
  )
}

####################################
## Coordinates in mm
####################################
pos <- which(common_mask, arr.ind = TRUE)

coords_2d <- data.frame(
  coord_X = 2 * pos[, 1] - 1,
  coord_Y = 2 * pos[, 2] - 1
)

stopifnot(
  nrow(coords_2d) == ncol(X_all)
)

####################################
## MMSE response
####################################
MMSE_all <- as.numeric(
  as.character(metadata$MMSE)
)

# Exclude subjects with missing MMSE
# No age restriction
keep <- is.finite(MMSE_all) & (metadata$Age >= 60)

Y <- MMSE_all[keep]
X <- X_all[keep, , drop = FALSE]

stopifnot(
  length(unique(Y)) > 1,
  all(Y >= 0 & Y <= 30),
  all(is.finite(X)),
  all(apply(X, 2, sd) > 0)
)

# Standardize X
X <- scale(X)

p <- ncol(X)
n <- nrow(X)

cat("\n===== MMSE information =====\n")
cat("Original subjects:", nrow(X_all), "\n")
cat("Excluded subjects:", sum(!keep), "\n")
cat("Remaining subjects:", n, "\n")

cat("\nMMSE summary:\n")
print(summary(Y))

cat("\nMMSE distribution:\n")
print(table(Y))

rm(result, X_all, metadata, common_mask)

####################################
## Generate Xk
####################################
set.seed(ParamsRowIndex)

time <- system.time({
  Xk <- create.second_order.fast(
    X,
    method = "asdp"
  )
})

stopifnot(
  identical(dim(X), dim(Xk)),
  all(is.finite(Xk))
)

####################################
## Gaussian Lasso regression
####################################
set.seed(24601)

mdl <- cv.glmnet(
  cbind(X, Xk),
  Y,
  alpha = 1,
  family = "gaussian",
  type.measure = "mse"
)

cvlambda <- mdl$lambda.min

beta <- as.numeric(
  coef(mdl, s = "lambda.min")
)[-1]

T <- abs(beta[1:p])
T_tilde <- abs(beta[(p+1):(2*p)])

W <- T - T_tilde

stopifnot(
  length(W) == p,
  all(is.finite(W))
)

idx <- which(W != 0)
z <- as.matrix(coords_2d)

####################################
## W diagnostics
####################################
cat("\n===== Experiment information =====\n")
cat("b =", ParamsRowIndex, "\n")
cat("n =", n, "\n")
cat("p =", p, "\n")
cat("p/n =", p / n, "\n")
cat("lambda.min =", cvlambda, "\n")
cat("Xk elapsed time =", time["elapsed"], "\n")

cat("\n===== W statistics =====\n")
cat("W > 0:", sum(W > 0), "\n")
cat("W < 0:", sum(W < 0), "\n")
cat("W = 0:", sum(W == 0), "\n")

####################################
## Utility function
####################################
make_new_res <- function(rej, method) {
  
  stopifnot(all(rej %in% idx))
  
  new_res <- data.frame(
    b = rep(ParamsRowIndex, length(idx)),
    voxel_idx = idx,
    coord_X = coords_2d$coord_X[idx],
    coord_Y = coords_2d$coord_Y[idx],
    W = W[idx],
    W_sign = ifelse(
      W[idx] > 0, "positive", "negative"
    ),
    method = rep(method, length(idx)),
    level = rep(alpha, length(idx)),
    selected = idx %in% rej
  )
  
  return(new_res)
}

####################################
## Check whether discoveries are possible
####################################
min_positive <- ceiling(1 / alpha)

skip_adaknockoff <- sum(W > 0) < min_positive

if (skip_adaknockoff) {
  message(
    "Too few positive W: ", sum(W > 0),
    ". All methods will select 0 variables."
  )
}

####################################
## Vanilla knockoff
####################################
tau <- knockoff.threshold(
  W,
  fdr = alpha,
  offset = 1
)

rej_vanilla <- which(W >= tau)

new_res <- make_new_res(
  rej_vanilla,
  "vanilla"
)

all_res <- rbind(all_res, new_res)

cat("Vanilla selected:", length(rej_vanilla), "\n")

####################################
## Adaknockoff with glm
####################################
if (!skip_adaknockoff) {
  
  res <- filter_glm(
    W, z,
    alpha = alpha,
    offset = 1
  )
  
  rej_glm <- res$rejs[[1]]
  
} else {
  rej_glm <- integer(0)
}

new_res <- make_new_res(
  rej_glm,
  "adakn_glm"
)

all_res <- rbind(all_res, new_res)

cat("GLM selected:", length(rej_glm), "\n")

####################################
## Adaknockoff with gam
####################################
if (!skip_adaknockoff) {
  
  res <- filter_gam(
    W, z,
    alpha = alpha,
    offset = 1,
    df = 5
  )
  
  rej_gam <- res$rejs[[1]]
  
} else {
  rej_gam <- integer(0)
}

new_res <- make_new_res(
  rej_gam,
  "adakn_gam"
)

all_res <- rbind(all_res, new_res)

cat("GAM selected:", length(rej_gam), "\n")

####################################
## Adaknockoff with random forest
####################################
if (!skip_adaknockoff) {
  
  res <- filter_randomForest(
    W, z,
    alpha = alpha,
    offset = 1
  )
  
  rej_rf <- res$rejs[[1]]
  
} else {
  rej_rf <- integer(0)
}

new_res <- make_new_res(
  rej_rf,
  "adakn_rf"
)

all_res <- rbind(all_res, new_res)

cat("RF selected:", length(rej_rf), "\n")

####################################
## Adaknockoff with EM algorithm
####################################
if (!skip_adaknockoff) {
  
  res <- filter_EM(
    W, z,
    alpha = alpha,
    offset = 1,
    cutoff = 0
  )
  
  rej_em <- res$rejs[[1]]
  
} else {
  rej_em <- integer(0)
}

new_res <- make_new_res(
  rej_em,
  "adakn_em"
)

all_res <- rbind(all_res, new_res)

cat("EM selected:", length(rej_em), "\n")

####################################
## Selection summary
####################################
selection_summary <- data.frame(
  b = ParamsRowIndex,
  method = c(
    "vanilla",
    "adakn_glm",
    "adakn_gam",
    "adakn_rf",
    "adakn_em"
  ),
  n_selected = c(
    length(rej_vanilla),
    length(rej_glm),
    length(rej_gam),
    length(rej_rf),
    length(rej_em)
  ),
  n_positive_W = sum(W > 0),
  n_negative_W = sum(W < 0),
  n_zero_W = sum(W == 0)
)

cat("\n===== Selection summary =====\n")
print(selection_summary)

####################################
## Save results
####################################
out_dir <- "results/OASIS_real_data_2mm/MMSE_over_60"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Nonzero W statistics and selections
out_file <- file.path(
  out_dir,
  sprintf("W_results_b%03d.csv", ParamsRowIndex)
)

write_csv(all_res, out_file)

# Selection summary
summary_file <- file.path(
  out_dir,
  sprintf("summary_b%03d.csv", ParamsRowIndex)
)

write_csv(selection_summary, summary_file)

cat("\nFinished:", out_file, "\n")