# Bootstrap functions
# Author: Cristina Chavez 
# date: 19/03/2024



simulate <- function(i, data.used){
  

  
  
  # Step 3: Simulate Spatial Data
  
  
  
  variogram_model <- ~ RMnugget(var =nugget_sill)+
    RMexp(scale = matern_range, var = matern_sill )
  
  
  error_hat_sigma <- RFsimulate(variogram_model, x = grd, n=1)
  
  estoc <-  error_hat_sigma@data$variable1
  
  
  y <-  hat_beta[1]+  hat_beta[2]*data.used$x.2 +  hat_beta[3]*data.used$x.3 +  hat_beta[4]*data.used$x.6 + 
    hat_beta[5]*data.used$x.7 +   hat_beta[6]*data.used$x.8 + 
    hat_beta[7]*data.used$x.9 +  hat_beta[8]*data.used$x.10 + estoc
  
  output <- data.frame(y=y ,
                       x.2=data.used$x.2,
                       x.3=data.used$x.3,
                       x.6=data.used$x.6,
                       x.7=data.used$x.7,
                       x.8=data.used$x.8,
                       x.9=data.used$x.9,
                       x.10=data.used$x.10,
                       error = estoc,
                       X=error_hat_sigma@coords[,1],
                       Y=error_hat_sigma@coords[,2],
                       sim = i)
  
  return(output)
}


#compute spatial correlation
correl <- function(all_data, lags) {
  X=matrix(0, nrow=50, ncol=50)
  for (i in 1:50) {
    for (j in 1:50) {
      X[i,j]=all_data$residuals[all_data$y==Xvec[i]  & all_data$x==Xvec[j]]
    } 
  }
  n <- nrow(X)
  m <- ncol(X)
  moy <- mean(X)
  var <- sum(X * X) / (n*m) - moy * moy
  
  
  
  n_lags <- length(lags)
  Y <- X - moy
  cor_vertical <- matrix(0, nrow = n_lags, ncol = 1)
  cor_horizontal <- matrix(0, nrow = n_lags, ncol = 1)
  cor_diagonal <- matrix(0, nrow = n_lags, ncol = 1)
  
  for (k in 0:20) {
    # correlations for vertical direction
    Yp <- Y[1:(n-k), 1:m]
    Yij <- Y[(k+1):n,1:m]
    nb <- (n - k) * m
    cov <- sum(Yij * Yp) / nb
    cor_vertical[k,1] <- cov / var
  }
  
  for (k in 0:20) {
    # correlations for horizontal direction
    Yp <- Y[1:n, 1:(m-k)]
    Yij <- Y[1:n,(k+1):m]
    nb <- (n - k) * m
    cov <- sum(Yij * Yp) / nb
    cor_horizontal[k,1] <- cov / var
  }
  
  
  for (k in 0:20) {
    # correlations for diagonal direction
    Yp <- Y[1:(n-k), 1:(m-k)]
    Yij <- Y[(k+1):n,(k+1):m]
    nb <- (n - k) * (m - k)
    cov <- sum(Yij * Yp) / nb
    cor_diagonal[k,1] <- cov / var
  }
  
  
  f <-tibble(lags=lags,sac_vertical=cor_vertical, sac_horizontal=cor_horizontal, sac_diagonal=cor_diagonal)
  return(f)
}


#obtain residuals
get_residuals <- function(data){
  ols <-lm(y ~ x.2 + x.3 + x.6 + x.7 + x.8 + x.9 + x.10, data = data) 
  out<-data.frame(residuals = residuals(ols), x=grd$X, y=grd$Y)
  return(out)
}
