# General information ----
# Description:  Full study implementation with data from Ecography paper:
#               Cross-validation strategies for data with temporal, 
#               spatial, hierarchical, or phylogenetic structure
# Author: Cristina Olimpia Chavez Chong
# ORCID ID:0000-0002-2719-9246
# Date: 30 january 2020
#Last modified: 


####
####
####  BOX 1 - Spatial blocking
####  ------------------------
####
####  CONTENTS:
####  ---------
####  1. Simulate the landscapes
####  2. Ideal error estimation Roberts code
####     2a. Ideal error estimation Cristina code
####  3. Spatially buffered leave-one-out CV Roberts code
####     3a. Spatially buffered leave-one-out CV Cristina code



####  PACKAGES AND FUNCTIONS

# Random Gaussian fields
#install.packages("RandomFields")
library(RandomFields)

# Random Forests
#install.packages("randomForest")
library(randomForest)

# Parallel processing
#install.packages("doParallel")
library(doParallel)

# RMSE calculation
#install.packages("hydroGOF")
library(hydroGOF)

# Autocorrelation
#install.packages("gstat")
library(gstat)
#install.packages(automap)
library(automap)

# Distance matrices
#install.packages("fields")
library(fields)

# Nearest neighbour searches
#install.packages("yaImpute")
library(yaImpute)

# Data management
#install.packages("plyr")
library(plyr)
#install.packages("reshape")
library(reshape)

# Plotting
#install.packages("ggplot2")
library(ggplot2)


## PART 1 - Simulate the landscapes
## -------------------------------
##
## These landscapes have:
##    - One long range SAC as "temp" with a RMgauss covariance model,
##    - A "precip" variable with a bit more noise and a bit shorter range, and
##    - RMexp and another intermediate RMexp as "noise"


# # Set the number of simulated surfaces to run
n.sims <- 100

# Build the base grids
gridsize = c(50L, 50L)
Xvec <- seq(0, 1, len = gridsize[1])
Yvec <- seq(0, 1, len = gridsize[2])
grd <- expand.grid(Y = Yvec, X = Xvec)
lon <- grd$X
lat <- grd$Y
n <- gridsize[1]*gridsize[2]
r <- gridsize[1]
c <- gridsize[2]

# ## Simulate landscapes
# # LOOP for all simulated surfaces
# for(i in 1:n.sims){
# 
#   ## FIRST, smulate the spatially structured environment
# 
#   # Some other env var is just standard (could be soil or topography or whatever)
#   expCov <- RMexp(var = 0.1, scale = 0.1)
#   x.1 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.1 <- scale(x.1)
# 
#   # "Precip" has a higher variance
#   expCov <- RMexp(var = 0.3, scale = 0.1)
#   x.2 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.2 <- scale(x.2)
# 
#   # "Temp" has a longer range
#   expCov <- RMgauss(var = 0.1, scale = 0.3) #0.4 was a bit much
#   x.3 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.3 <- scale(x.3)
# 
# 
#   ## SECOND, simulate the biotic interaction and the disease
# 
#   # Prevalence of disease
#   p.d <- 0.05
# 
#   # Add constant to x.2 and x.3 to keep them positive
#   t.ps <- -floor(min(x.2, x.3))
# 
#   # Set up disease with 1 where it occurs
#   x.4 <- rep(1, prod(gridsize))
# 
#   # Change locations to zero where the ratio of precip to temp isn't large enough to be
#   # in the percentile specified by prevalence (the top wet and warm locations have disease)
#   x.4[((x.2 + t.ps)/(x.3 + t.ps)) < quantile(((x.2 + t.ps)/(x.3 + t.ps)), (1 - p.d))] <- 0
# 
#   # Putting in "food" as a linear combination of previous variables
#   x.5 <- (x.1 + x.2 + x.3 + x.2*x.3)
#   x.5 <- scale(x.5)
# 
#   #  Add more "normal" variables as additional material for overfitting
#   expCov <- RMexp(var = 0.1, scale = 0.1)
#   x.6 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.6 <- scale(x.6)
#   x.7 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.7 <- scale(x.7)
#   x.8 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.8 <- scale(x.8)
#   expCov <- RMgauss(var = 0.1, scale = 0.3)
#   x.9 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.9 <- scale(x.9)
#   expCov <- RMgauss(var = 0.1, scale = 0.3)
#   x.10 <- as.vector(t(RFsimulate(expCov, x = Xvec, y = Yvec, spConform = FALSE)))
#   x.10 <- scale(x.10)
# 
# 
#   ## THIRD, smulate the species
# 
#   # Species should depend linearly on food (x.5).
#   # Species should be limited by an interaction between precip and temp.
#   # In reality, water potential depends linearly on temp, but temp is in K, so the
#   # real variance is small and relatively unimportant compared to precip. I will simulate that
#   # here by turning the simulated temp into somewhat realistic temp and then doing calcs (precip/temp)
#   # as if it were in K (so add 273 first and in the end standardize the variable again)
#   # dependence on temp is unimodal f(x) = 1/(sqrt(2*pi)*sigma)*e^(-((x - mean)^2/(2*sigma^2)))
#   # I'll have sigma = 1 here and mean = 0
# 
#   # "water availability"
#   x.11 <- x.2/(x.3 + 273)
#   x.11 <- scale(x.11)
# 
#   # Gaussian dependence on temperature
#   x.12 <- 1/(sqrt(2*pi))*exp(-(x.3^2/4))
#   x.12 <- scale(x.12)
# 
#   # Gaussian dependence on water
#   x.13 <- 1/(sqrt(2*pi))*exp(-(x.2^2/4))
#   x.13 <- scale(x.13)
# 
#   # x.1 = some standard var such as soil - unknown to model
#   # x.5 = "food" a combination of x.1, x.2, x.3 and x.2*x.3
#   # x.12 and x.13, Gaussian response of temp and precip
#   y <- x.1 + x.5 + x.12 + x.13 + x.6
#   y <- scale(y)
# 
#   # Then use the water potential as limiting factor by reducing y to water potential where
#   # water potential is lower (x.11, "water potential" derived from x.2 and x.3)
#   y[y>x.11] <- x.11[y>x.11]
#   y[x.4 == 1] <- min(y)
# 
#   # Empty list for simulated landscapes (created on first loop)
#   if(i==1){sim.data <- list()}
#   sim.data[[i]] <- data.frame(y, mget(paste0("x.", 1:13)))
# 
# } # LOOP for all simulated surfaces
# 
# # Save the simulated data
#  save(sim.data, file="data/Complete simulated data Ecography paper 100sim.Rdata")
load("data/Complete simulated data Ecography paper 100sim.Rdata")

# Create complete table of simulated data (for ideal validation)
for(i in 1:n.sims){
  if(i==1){complete.data <- data.frame(SIM=i, sim.data[[1]])}
  complete.data <- rbind(complete.data, data.frame(SIM=i,sim.data[[i]]))
}






## PART 3 - Modelling and cross-validation
## ---------------------------------------
##
## Missing are the "food" x.5 that is directly a linear combination of the first 
## three x and thus highly related to them, x.1 that is just a low cor noise
## and x.4, which is "disease".




## PART 4 - Evaluation with spatially buffered leave-one-out
## ---------------------------------------------------------
##
## This spatially buffered LOO approach is slightly different from the one used in other boxes.
## Results, however, should be consistent between methods.



# Number of centers (LOO test sites) in x and y dimension (in that sequence)
n.centers <- c(50,50)


  
  ## Parallel processing
  # Set up parallel backend to use multiple processors
  # Need to finish with stopCluster(cl) below
  
  start_time <- Sys.time()
  cl<-makeCluster(6)
  registerDoParallel(cl)
  
  # Produce an output vector in each loop (rbind with dopar)
  
  cv.results <- foreach(i=1:n.sims, .combine=rbind ) %dopar% {
    
    
    
    # Packages for paralleisation
    library(randomForest)
    library(hydroGOF)
    library(dplyr)
    library(yaImpute)
    library(Rcpp)
    library(RcppEigen)
    library(fields)
    
    # Define simulated data set to use
    data.used <- sim.data[[i]]
    data.used$id <- c(1:n)
    
    ### Ideal = predicted to new landscapes----
    
    # Make prediction data set comprised of all other simulated datasets
    
    ideal.pred <- complete.data[complete.data$SIM!=i,]
    model.2<- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = data.used)
    pred.2 <- predict.lm(model.2, ideal.pred)
    mse.ideal <- mean((pred.2 - ideal.pred$y)^2)
    
    
    
    
    # List of LOO buffer sizes to run
    buffer.list <- Xvec[1:20]
    
    
    
    
    ###SLOO with buffer----
    n<-nrow(data.used)
    sloo <- rep(0, n) # initialize vector for sloo mse
    
    
    
    
    #Set buffer size
    for(dist.buffer in buffer.list){
      
      # Make empty data frame for buffer vs mse comparison (first loop only)
      if(dist.buffer==buffer.list[1]){
        
        loo.results.buffers.1 <- data.frame(Model=c("LM"), matrix(rep(NA,length(buffer.list)), nrow=1))
        names(loo.results.buffers.1) <- c("Model",paste0("MSE.LOO.",buffer.list))
        
        
      }
      
      
      
      # Define training and testing data
      # for (k in 1:(n.centers[1]*n.centers[2])){
      for (k in 1:n){
        # Empty results table for each center (first loop only)
        if(k==1){
          loo.results.centers <- data.frame(rep(NA, n))
          names(loo.results.centers) <- c("LM.error")
        }
        
        # Define the LOO center (test point)
        test.data <- data.used[k,]
        
        # Create distance matrix to center
        foo.dist <- rdist(grd[-k, c("X", "Y")], grd[k, c("X", "Y")])
        
        train.data <- data.used[foo.dist > dist.buffer,] # Consider only sites outside
        # the buffer area, distance to test set
        # greater than buffer size
        
        
        model.2<- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = train.data)
        
        # Test prediction to center
        # Write residuals to temporary results table
        
        loo.results.centers[k,"LM.error"] <-  predict(model.2, test.data) - test.data$y
        
        
      }
      
      loo.results.buffers.1[loo.results.buffers.1$Model=="LM",paste0("MSE.LOO.",dist.buffer)] <-
        mean(loo.results.centers$LM.error^2)
      
    }
    
    
    
    
    
    cv.out.2 <- data.frame(SIM=i, mse.ideal,
                           loo.results.buffers.1)
  }
  
  end_time <- Sys.time()
  
  
  
  
  
  
  # Finish the multiple clusters for parallel processing
  stopCluster(cl)
  
  # Save the results output
  #write.csv(cv.results, "Results/Results - RMSE for all simulations (ideal, sloo, skcv,sbcv) scale 10 sims 100 lm.csv", row.names=F)
  write.csv(cv.results, paste0("Results/Roberts_data/Results_MSE_for_all_simulations_50x50_ideal_sloo_sims_100_1_20_Roberts.csv"), row.names=F)
  
  



  
  ## PART 5 - Evaluation with spatially buffered blocked cross-validation
  ## ---------------------------------------------------------------------
  ##
  ## This spatially buffered LOO approach is slightly different from the one used in other boxes.
  ## Results, however, should be consistent between methods.
  
  
  

  ## Parallel processing
  # Set up parallel backend to use multiple processors
  # Need to finish with stopCluster(cl) below
  
  start_time <- Sys.time()
  cl<-makeCluster(6)
  registerDoParallel(cl)
  
  # Produce an output vector in each loop (rbind with dopar)
  
  cv.results <- foreach(i=1:n.sims, .combine=rbind ) %dopar% {
    
    
    
    # Packages for paralleisation
    library(randomForest)
    library(hydroGOF)
    library(dplyr)
    library(yaImpute)
    library(Rcpp)
    library(RcppEigen)
    library(fields)
    
    # Define simulated data set to use
    data.used <- sim.data[[i]]
    data.used$id <- c(1:n)
    
    ### Ideal = predicted to new landscapes----
    
    # Make prediction data set comprised of all other simulated datasets
    
    ideal.pred <- complete.data[complete.data$SIM!=i,]
    model.2<- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = data.used)
    pred.2 <- predict.lm(model.2, ideal.pred)
    mse.ideal <- mean((pred.2 - ideal.pred$y)^2)
    
    
    
    
    # List of LOO buffer sizes to run
    buffer.list <- Xvec[1:20]
    
    
    
    
    ###SLOO with buffer----
    n<-nrow(data.used)
    sloo <- rep(0, n) # initialize vector for sloo mse
    
    h <- 5 #set horizontal block length 
    v <- 5 #set vertical block length
    data.used$block <- as.factor(partition_block(h,v))
    n_blocks <- (r*c)/(v*h) #number of blocks
    
    # Loop for every buffer size
    for (dist.buffer in buffer.list){
      if (dist.buffer == buffer.list[1]){
        sbcv.results.buffers.1 <- data.frame( matrix(rep(NA,length(buffer.list)), nrow=1))
        names(sbcv.results.buffers.1) <- c(paste0("RMSE.SBCV.5x5.",buffer.list))
        
        
        
      }
      
      for (k in 1:n_blocks){
        if(k==1){
          sbcv.results.blocks <- data.frame(rep(NA, n_blocks))
          names(sbcv.results.blocks) <- c("LM.error")
          # names(sbcv.results.blocks) <- c("GLM.error")
        }
        
        ##SBCV 
        test.data <- data.used[data.used$block == k,]
    
        train.data <- data.used[data.used$block != k,]
        
        
        # Create distance matrix to center
        foo.dist <- rdist(grd[data.used$block != k, c("X", "Y")], grd[data.used$block == k, c("X", "Y")],compact = FALSE)
        
        tmp<- foo.dist > dist.buffer
        tmp2 <- apply(tmp, 1, prod)
        
        train.data <- train.data[ tmp2 == 1,]
    
        
        
        model.2<- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = train.data)
        
        # Test prediction to center
        # Write residuals to temporary results table
        
        sbcv.results.blocks[k,"LM.error"] <-  mean((predict.lm(model.2, test.data) - test.data$y)^2)
        
        
      }
      
      sbcv.results.buffers.1[paste0("RMSE.SBCV.5x5.",dist.buffer)] <-
        mean(sbcv.results.blocks$LM.error)
      
    }
    
    h <- 10 #set horizontal block length 
    v <- 10 #set vertical block length
    data.used$block <- as.factor(partition_block(h,v))
    n_blocks <- (r*c)/(v*h) #number of blocks
    
    # Loop for every buffer size
    for (dist.buffer in buffer.list){
      if (dist.buffer == buffer.list[1]){
        sbcv.results.buffers.1.1 <- data.frame( matrix(rep(NA,length(buffer.list)), nrow=1))
        names(sbcv.results.buffers.1.1) <- c(paste0("RMSE.SBCV.10x10.",buffer.list))
        
        
        
      }
      
      for (k in 1:n_blocks){
        if(k==1){
          sbcv.results.blocks <- data.frame(rep(NA, n_blocks))
          names(sbcv.results.blocks) <- c("LM.error")
          # names(sbcv.results.blocks) <- c("GLM.error")
        }
        
        ##SBCV 
        test.data <- data.used[data.used$block == k,]
        
        train.data <- data.used[data.used$block != k,]
        
        
        # Create distance matrix to center
        foo.dist <- rdist(grd[data.used$block != k, c("X", "Y")], grd[data.used$block == k, c("X", "Y")],compact = FALSE)
        
        tmp<- foo.dist > dist.buffer
        tmp2 <- apply(tmp, 1, prod)
        
        train.data <- train.data[ tmp2 == 1,]
        
        
        
        model.2<- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = train.data)
        
        # Test prediction to center
        # Write residuals to temporary results table
        
        sbcv.results.blocks[k,"LM.error"] <-  mean((predict.lm(model.2, test.data) - test.data$y)^2)
        
        
      }
      
      sbcv.results.buffers.1.1[paste0("RMSE.SBCV.10x10.",dist.buffer)] <-
        mean(sbcv.results.blocks$LM.error)
      
    }
    
    
    
    cv.out.2 <- data.frame(SIM=i, mse.ideal,
                           sbcv.results.buffers.1, sbcv.results.buffers.1.1)
  }
  
  end_time <- Sys.time()
  
  
  
  
  
  
  # Finish the multiple clusters for parallel processing
  stopCluster(cl)
  
  # Save the results output
  #write.csv(cv.results, "Results/Results - RMSE for all simulations (ideal, sloo, skcv,sbcv) scale 10 sims 100 lm.csv", row.names=F)
  write.csv(cv.results, paste0("Results/Roberts_data/Results_MSE_for_all_simulations_50x50_ideal_sbcv_sims_100_1_20_Roberts.csv"), row.names=F)
  
  
  
  
  