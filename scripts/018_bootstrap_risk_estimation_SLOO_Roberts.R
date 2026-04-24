# Bootstrap computation time
# Author: Cristina Chavez 
# date: 19/03/2024

# This script aims at performing the bootstrap algorithm for determining the optimal h computation time,
# with B= 499.for 9 realizations of a process in a n=60x80   grid with theta = 1,5,8,12,16.
# We will perform SLOO in a subsample of location with n_l = nxp, p=0.5, and we will check buffer sizes
# in [h_{SAC=0.1}-3, h_{SAC=0.1}+5]

#Load libraries
library(sp)
library(automap)
library(tidyverse)
library(reshape)
library(doParallel)
library(fields)
library(iterators)
library(gstat)
library(RandomFields)
# choose at random 10 realizations
indexes <-sample.int(100, 10)

gridsize = c(50L, 50L)
Xvec <- seq(0, 1, len = gridsize[1])
Yvec <- seq(0, 1, len = gridsize[2])
grd <- expand.grid(Y = Yvec, X = Xvec)
lon <- grd$X
lat <- grd$Y

load("data/Complete simulated data Ecography paper 100sim.Rdata")

for (index in indexes) {
  
  
  #Select one realization
  data <- sim.data[[index]]
  
  
  
  # Estimate parameters of the model----
  
  model <- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = data) #Adjust linear model
  
  residuals <- as.data.frame(model$residuals) # get the residuals, lm returns centered residuals
  
  hat_beta <- model$coefficients
  
  coordinates <- as.matrix(grd[, c("X", "Y")])
  
  res<- data.frame(residuals=residuals)
  
  res_sp<-SpatialPointsDataFrame(coords=coordinates, data=res)
  
  # fit variogram
  vmodel <- variogram(model.residuals~1, res_sp)
  v.fit = fit.variogram(vmodel, vgm(c( "Exp", "Sph", "Gau")), fit.method=7, fit.kappa = TRUE)
  
  plot(vmodel, v.fit)
  
  v.type <- as.character(v.fit$model[2])
  
  # Parameters for the model 
  nugget_sill = v.fit$psill[v.fit$model=="Nug"]
  matern_sill = v.fit$psill[v.fit$model!="Nug"]
  matern_range = v.fit$range[v.fit$model!="Nug"] # Range
  matern_smoothness = v.fit$kappa[v.fit$model!="Nug"]  # Smoothness  
  
  n.sims=499
  # Generate B=n.sims realizations using the estimated coefficients and covariance matrix----
  sims_list <- lapply(as.list(seq(1:n.sims)), simulate, data.used = data)
  
  # join all data for Ideal risk computation
  all_data = do.call(rbind,  sims_list)
  
  # Compute ideal risk----
  ideal.pred <- all_data
  
  pred.2 <- predict.lm(model, ideal.pred)
  
  mse.ideal <- mean((pred.2 - ideal.pred$y)^2)
  
  
  # Determine interval to search for optimal buffer by selecting a vicinity of h_{SAC=0.1}----
  residuals <- lapply(sims_list, get_residuals)
  
  
  # compute correlations using custom function
  lags <- Xvec
  cor <-lapply(residuals, correl, lags=lags)
  
  
  # find h_{SAC=0.1}
  temp <- melt(cor, id.vars=c("sac_vertical","sac_horizontal", "sac_diagonal", "lags"))%>%
    group_by(lags)%>%mutate(mean_sac_vertical=mean(sac_vertical),
                            mean_sac_horizontal=mean(sac_horizontal),
                            mean_sac_diagonal=mean(sac_diagonal))%>%
    dplyr::select(lags, mean_sac_vertical)%>%
    distinct()%>%mutate(sac_0.1=abs(mean_sac_vertical-0.1))
  
  
  hSAC <- temp$lags[which(temp$sac_0.1==min(temp$sac_0.1))]
  
  # establish interval to search for h*
  lags_bootstrap <- temp$lags[(which(temp$sac_0.1==min(temp$sac_0.1))-3):(which(temp$sac_0.1==min(temp$sac_0.1))+5)]
  
  
  # Do SLOO

  
  start_time <- Sys.time()
  cl<-makeCluster(12)
  registerDoParallel(cl)
  
  
  # Produce an output vector in each loop (rbind with dopar)
  
  cv.results <- foreach(i=1:n.sims, .combine=rbind ) %dopar% {
    
    
    
    
    # Packages for paralleisation
    
    library(dplyr)
    library(fields)
    
    
    # Define simulated data set to use
    data.used <- sims_list[[i]]
    n <- nrow(data.used)
    data.used$id <- c(1:n)
    
    ### Ideal = predicted to new landscapes----
    
    # Make prediction data set comprised of all other simulated datasets
    
    ideal.pred <- all_data[all_data$sim!=i,]
    model.2 <- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = data) #Adjust linear model
    pred.2 <- predict.lm(model.2, ideal.pred)
    mse.ideal <- mean((pred.2 - ideal.pred$y)^2)
    
    
    
    
    # List of LOO buffer sizes to run
    buffer.list <- lags_bootstrap
    
    
    
    
    #Get centers 
    forloo <- data.used
    p=0.5
    forloo_random <-data.used %>% sample_n(n*p) %>% arrange(id)
    
    
    
    ###SLOO with buffer----
    
    #Set buffer size
    for(dist.buffer in buffer.list){
      
      # Make empty data frame for buffer vs mse comparison (first loop only)
      if(dist.buffer==buffer.list[1]){
        
        loo.results.buffers.1 <- data.frame(Model=c("LM"), matrix(rep(NA,length(buffer.list)), nrow=1))
        names(loo.results.buffers.1) <- c("Model",paste0("MSE.LOO.",buffer.list))
        
        
      }
      
      
      
      # Define training and testing data
      # for (k in 1:(n.centers[1]*n.centers[2])){
      for (k in c(1:(n*p))){
        # Empty results table for each center (first loop only)
        if(k==1){
          loo.results.centers <- data.frame(rep(NA, n*p))
          names(loo.results.centers) <- c("LM.error")
        }
        
        # Define the LOO center (test point)
        test.data <- data.used[k,]
        
        # Create distance matrix to center
        foo.dist <- rdist(grd[-k, c("X", "Y")], grd[k, c("X", "Y")])
        
        train.data <- data.used[foo.dist > dist.buffer,] # Consider only sites outside
        # the buffer area, distance to test set
        
        
        model.2 <- lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = train.data) #Adjust linear model
        
        # Test prediction to center
        # Write residuals to temporary results table
        
        loo.results.centers[k,"LM.error"] <-  predict(model.2, test.data) - test.data$y
        
        
      }
      
      loo.results.buffers.1[loo.results.buffers.1$Model=="LM",paste0("MSE.LOO.",dist.buffer)] <-
        mean(loo.results.centers$LM.error^2)
      
    }
    
    
    
    
    
    cv.out.2 <- data.frame(SIM=i, mse.ideal,
                           loo.results.buffers.1, Proc_time = Sys.time())
  }
  
  end_time <- Sys.time()
  
  
  
  
  
  
  # Finish the multiple clusters for parallel processing
  stopCluster(cl)
  write.csv(cv.results,paste0("Results/bootstrap/Results_MSE_bootstrap_",n.sims,"_50x50_sim",index,"gstat_Roberts.csv"))
  
  print(paste0("finished realization with index ", index, " of scale . It took me", end_time-start_time))
}






