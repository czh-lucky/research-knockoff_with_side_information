#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
ParamsRowIndex <- as.integer(args[1])
if (is.na(ParamsRowIndex)==1){
  ParamsRowIndex = 1
}

id <- as.integer(args[2])
if (is.na(id)==1){
  id = 17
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
suppressMessages(library("mgcv"))
suppressMessages(library("rdist"))

source_gitfile <- function(filename){
  source(sprintf("%s.R", filename))
}

file_vec <- c("./utils/utils_side_information/all_other_methods","./utils/utils_side_information/adaptive_knockoff","./utils/utils_side_information/filter_EM",
              "./utils/utils_side_information/filter_gam","./utils/utils_side_information/filter_glm","./utils/utils_side_information/filter_randomForest", 
              "./utils/utils_side_information/All_q_est_functions", "./utils/utils_side_information/accumulation_test_functions")
getfile <- sapply(file_vec,source_gitfile)

config <- read.csv("config/experiments_simulation_2d.csv")
source("utils/knockoff_functions.R")

####################################
## Parameters
####################################
set.seed(24601)

config_row <- config[config$run_id == id, ]

side <- 20
l <- config_row$l
n <- config_row$n
p <- as.integer(l^2)

alphalist = seq(0.3, 0.01, -0.01)
Sigma = diag(rep(1,p))
amp = 25
settingName = "results/simulation2d"
all_res <- data.frame()

####################################
## determining the signals
####################################
nonzero = c()

grid_index <- seq(-side, (side - 1), length.out = l)

cor_hypothesis <- expand.grid(grid_index, grid_index)

for (i in 1:p){
  xh = (cor_hypothesis[i,1])/9
  yh =(cor_hypothesis[i,2])/9
  dist = (xh^2+yh^2-2)^4-xh^3*yh^5
  dist3 = ((xh+1)^2+(yh-10/8)^2-0.015)
  dist4 = ((xh-1)^2+(yh+10/8)^2-0.015)
  
  if(dist<0 ) nonzero = c(nonzero,i)
  if(dist3<0 ) nonzero = c(nonzero,i)
  if(dist4<0 ) nonzero = c(nonzero,i)
}

# covariance matrix
Sigma = exp(-3*pdist(cor_hypothesis, metric = "euclidean", p = 2)^2)

stopifnot(
  nrow(cor_hypothesis) == p,
  all(dim(Sigma) == c(p, p))
)

k = length(nonzero)
beta0 = amp * (1:p %in% nonzero)*sign(rnorm(p)) / sqrt(n)
y.sample = function(X) rbinom(n, 1, plogis(X %*% beta0))

####################################
## Generating data
####################################
set.seed(ParamsRowIndex)
X = matrix(rnorm(n*p),n) %*% chol(Sigma)
y = y.sample(X)

####################################
## Vanilla  knockoff
####################################
system.time({Xk = create.gaussian.fast(X,rep(0,p),Sigma)})
mdl = cv.glmnet(cbind(X,Xk),y,alpha=1,family = "binomial")
cvlambda = mdl$lambda.min
beta = mdl$glmnet.fit$beta[,mdl$lambda ==mdl$lambda.min]
T = abs(beta[1:p])
T_tilde = abs(beta[(p+1):(2*p)])
T_max = pmax(T,T_tilde)
W = T-T_tilde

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
z = as.matrix(cor_hypothesis)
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

dir.create(settingName, recursive = TRUE, showWarnings = FALSE)

out_dir <-file.path(settingName, sprintf("simulation_id_%02d_b_%02d.csv", id, ParamsRowIndex))
write.csv(all_res, out_dir)