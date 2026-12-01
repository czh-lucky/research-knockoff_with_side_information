#!/usr/bin/env Rscript
## Start of problem independent section
args <- commandArgs(trailingOnly = TRUE)

ParamsRowIndex <- as.integer(args[1])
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
source("utils/selected_X_4mm.R")
source("utils/knockoff_functions.R")

####################################
## Parameters
####################################
alpha <- 0.3
all_res <- data.frame()

####################################
## Load OASIS 4mm data
####################################
result <- readRDS("data/processed_data_OASIS_4mm/OASIS_MR1_z90_415_4mm.rds")

coords_2d <- result$coords

Y <- result$metadata$Age
X <- result$X
X <- scale(X)
p <- ncol(X)
n <- nrow(X)
rm(result)


####################################
## Generate Xk
####################################
set.seed(ParamsRowIndex)
system.time({
  Xk <- create.second_order.fast(
    X,
    method = "asdp"
  )
}) -> time


####################################
## Lasso regression
####################################
mdl <- cv.glmnet(cbind(X, Xk), Y, alpha = 1, 
                 family = "gaussian", type.measure = "mse")
cvlambda <- mdl$lambda.min
beta <- as.numeric(coef(mdl, s = "lambda.min"))[-1]
T <- abs(beta[1:p])
T_tilde <- abs(beta[(p+1):(2*p)])
W <- T - T_tilde

idx <- which(W != 0 )
z <- as.matrix(coords_2d)

####################################
## W diagnostics
####################################
cat("\n===== Experiment information =====\n")
cat("n =", n, "\n")
cat("p =", p, "\n")
cat("lambda.min =", cvlambda, "\n")

cat("\n===== W statistics =====\n")
cat("W > 0:", sum(W > 0), "\n")
cat("W < 0:", sum(W < 0), "\n")
cat("W = 0:", sum(W == 0), "\n")

####################################
## Vanilla  knockoff
####################################
tau <- knockoff.threshold(W, fdr = alpha, offset = 1)
rej <- which(W>=tau)

cat("\nSelected voxels:", length(rej), "\n")

new_res <- data.frame(
  b = ParamsRowIndex,
  voxel_idx = idx,
  coord_X = coords_2d$coord_X[idx],
  coord_Y = coords_2d$coord_Y[idx],
  W = W[idx],
  W_sign = ifelse(W[idx] > 0, "positive", "negative"),
  method = "vanilla",
  level = alpha,
  selected = idx %in% rej
)

all_res <- rbind(all_res, new_res)

####################################
## Adaknockoff with glm
####################################
res <- filter_glm(W, z, alpha = alpha, offset = 1)
rej <- res$rejs[[1]]

new_res <- data.frame(
  b = ParamsRowIndex,
  voxel_idx = idx,
  coord_X = coords_2d$coord_X[idx],
  coord_Y = coords_2d$coord_Y[idx],
  W = W[idx],
  W_sign = ifelse(W[idx] > 0, "positive", "negative"),
  method = "adakn_glm",
  level = alpha,
  selected = idx %in% rej
)

all_res <- rbind(all_res, new_res)

cat("GLM selected:", length(rej), "\n")

####################################
## Adaknockoff with gam
####################################
res <- filter_gam(W, z, alpha = alpha, offset = 1, df = 5)
rej <- res$rejs[[1]]

new_res <- data.frame(
  b = ParamsRowIndex,
  voxel_idx = idx,
  coord_X = coords_2d$coord_X[idx],
  coord_Y = coords_2d$coord_Y[idx],
  W = W[idx],
  W_sign = ifelse(W[idx] > 0, "positive", "negative"),
  method = "adakn_gam",
  level = alpha,
  selected = idx %in% rej
)

all_res <- rbind(all_res, new_res)

cat("GAM selected:", length(rej), "\n")

####################################
## Adaknockoff with random forest
####################################
res <- filter_randomForest(W, z, alpha = alpha, offset = 1)
rej <- res$rejs[[1]]

new_res <- data.frame(
  b = ParamsRowIndex,
  voxel_idx = idx,
  coord_X = coords_2d$coord_X[idx],
  coord_Y = coords_2d$coord_Y[idx],
  W = W[idx],
  W_sign = ifelse(W[idx] > 0, "positive", "negative"),
  method = "adakn_rf",
  level = alpha,
  selected = idx %in% rej
)

all_res <- rbind(all_res, new_res)

cat("RF selected:", length(rej), "\n")

####################################
## Adaknockoff with EM algorithm
####################################
res <- filter_EM(W, z, alpha = alpha, offset = 1, cutoff = 0)
rej <- res$rejs[[1]]

new_res <- data.frame(
  b = ParamsRowIndex,
  voxel_idx = idx,
  coord_X = coords_2d$coord_X[idx],
  coord_Y = coords_2d$coord_Y[idx],
  W = W[idx],
  W_sign = ifelse(W[idx] > 0, "positive", "negative"),
  method = "adakn_em",
  level = alpha,
  selected = idx %in% rej
)

all_res <- rbind(all_res, new_res)

####################################
## Save results
####################################
out_dir <- "results/OASIS_real_data_4mm/Age"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(
  out_dir,
  sprintf("W_results_b%03d.csv", ParamsRowIndex)
)

write_csv(all_res, out_file)

cat("Finished:", out_file, "\n")





