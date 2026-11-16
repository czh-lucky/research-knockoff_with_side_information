#!/usr/bin/env Rscript
## Start of problem independent section
args <- commandArgs(trailingOnly = TRUE)
id <- as.integer(args[1])
if(is.na(id) == 1){
  id = 1
}

ParamsRowIndex <- as.integer(args[2])
if(is.na(ParamsRowIndex)==1){
  ParamsRowIndex = 1
}

####################################
## Libraries and sources
####################################
# suppressMessages(library("adaptMT"))
suppressMessages(library("splines"))
suppressMessages(library("knockoff"))
suppressMessages(library("dplyr"))
suppressMessages(library("corpcor"))
suppressMessages(library("glmnet"))
suppressMessages(library("MASS"))
suppressMessages(library("gam"))
suppressMessages(library("randomForest"))
# suppressMessages(library("tidyverse"))
suppressMessages(library("readr"))
suppressMessages(library("mgcv"))
# suppressMessages(library("flare"))

source_gitfile <- function(filename){
  source(sprintf("%s.R", filename))
}

file_vec <- c("./utils/utils_side_information/all_other_methods","./utils/utils_side_information/adaptive_knockoff","./utils/utils_side_information/filter_EM",
              "./utils/utils_side_information/filter_gam","./utils/utils_side_information/filter_glm","./utils/utils_side_information/filter_randomForest", 
              "./utils/utils_side_information/All_q_est_functions", "./utils/utils_side_information/accumulation_test_functions")
getfile <- sapply(file_vec,source_gitfile)

# Parameter

alphalist <- seq(0.3, 0.01, -0.01)
all_res <- data.frame()

W_all <- readRDS("results/vanilla_knockoff_OASIS/amp25_n250_B10/W_statistics.rds")
key <- sprintf("run%02d_b%02d", id, ParamsRowIndex)
info <- W_all$W_results[[key]]

if (is.null(info)){
  stop("Cannot find experiment: ", key)
}

W <- info$W
beta0 <- info$beta0
signal_idx <- info$signal_idx
k <- info$k_true
coords_2d <- W_all$coords

stopifnot(is.numeric(W))
stopifnot(length(W) == length(beta0))
stopifnot(length(signal_idx) == k)

cat("Run:", id, "\n")
cat("Monte Carlo:", ParamsRowIndex, "\n")
cat("Number of signals:", k, "\n")
cat("Number of W statistics:", length(W), "\n")

####################################
## Vanilla  knockoff
####################################
fdp = c()
power = c()
for (i in alphalist ){
  tau = knockoff.threshold(W,fdr = i,offset = 1)
  rej = which(W>=tau)
  fdp = c(fdp,sum(beta0[rej]==0)/max(length(rej),1))
  power = c(power,sum(beta0[rej]!=0)/max(k,1))
}

new_res <- data.frame(power = power, fdp = fdp, method = "vanilla", level = alphalist)
all_res <- rbind(all_res, new_res)

####################################
## Adaknockoff with glm
####################################
z = as.matrix(coords_2d)
res = filter_glm(W,z,alpha =alphalist,offset=1)
fdp = c()
power = c()
for (i in 1:length(alphalist)){
  if(res$nrejs[[i]]>0){
    rej  = res$rejs[[i]]
    fdp = c(fdp,sum(beta0[rej]==0)/max(length(rej),1))
    power = c(power,sum(beta0[rej]!=0)/max(k,1))
    
  }else{
    fdp = c(fdp,0)
    power = c(power,0)
  }
}

new_res <- data.frame(power = power, fdp = fdp, method = "adakn_glm", level = alphalist)
all_res <- rbind(all_res, new_res)

####################################
## Adaknockoff with gam
####################################
res = filter_gam(W,z,alpha =alphalist,offset=1,df=5)
fdp = c()
power = c()
for (i in 1:length(alphalist)){
  if(res$nrejs[[i]]>0){
    rej  = res$rejs[[i]]
    fdp = c(fdp,sum(beta0[rej]==0)/max(length(rej),1))
    power = c(power,sum(beta0[rej]!=0)/max(k,1))
    
  }else{
    fdp = c(fdp,0)
    power = c(power,0)
  }
}

new_res <- data.frame(power = power, fdp = fdp, method = "adakn_gam", level = alphalist)
all_res <- rbind(all_res, new_res)

####################################
## Adaknockoff with random forest
####################################
res = filter_randomForest(W,z,alpha =alphalist,offset=1)
fdp = c()
power = c()
for (i in 1:length(alphalist)){
  if(res$nrejs[[i]]>0){
    rej  = res$rejs[[i]]
    fdp = c(fdp,sum(beta0[rej]==0)/max(length(rej),1))
    power = c(power,sum(beta0[rej]!=0)/max(k,1))
    
  }else{
    fdp = c(fdp,0)
    power = c(power,0)
  }
}


new_res <- data.frame(power = power, fdp = fdp, method = "adakn_rf", level = alphalist)
all_res <- rbind(all_res, new_res)

####################################
## Adaknockoff with EM algorithm
####################################
res = filter_EM(W,z,alpha =alphalist,offset=1,cutoff = 0)
fdp = c()
power = c()
for (i in 1:length(alphalist )){
  if(res$nrejs[[i]]>0){
    rej  = res$rejs[[i]]
    fdp = c(fdp,sum(beta0[rej]==0)/max(length(rej),1))
    power = c(power,sum(beta0[rej]!=0)/max(k,1))
    
  }else{
    fdp = c(fdp,0)
    power = c(power,0)
  }
}


new_res <- data.frame(power = power, fdp = fdp, method = "adakn_em", level = alphalist)
all_res <- rbind(all_res, new_res)

out_dir <- "results/vanilla_knockoff_OASIS/amp25_n250_B10/all_knockoffs/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file_name <- sprintf("run%02d_%02d.csv", id, ParamsRowIndex)
out_file <- file.path(out_dir, file_name)

write_csv(all_res, out_file)
