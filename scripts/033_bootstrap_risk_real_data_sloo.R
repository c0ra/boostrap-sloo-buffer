
# Bootstrap + SLOO on real-data dataset


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(fields)
  library(automap)
  library(gstat)
  library(sp)
  library(reshape)
  library(doParallel)
  library(foreach)
  library(MASS)
})

set.seed(123)

# ---- Config ----
n_sims <- 499
p_subsample <- 0.5
n_cores <- max(1, parallel::detectCores() - 1)
target_sac <- 0.1
window_left <- 3
window_right <- 3
input_file <- "data/real_data_df_final.rds"
output_dir <- "Results/bootstrap"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop(
    paste0(
      "Missing input file: ", input_file, "\n",
      "Create it from Report/real-data.Rmd after df_final is built, e.g.:\n",
      "saveRDS(df_final, 'data/real_data_df_final.rds')"
    )
  )
}

df_final <- readRDS(input_file)


data_base <- df_final %>%
  dplyr::select(lon, lat, ndvi, elevation, southness, slope) %>%
  mutate(id = row_number())

# ---- 1) Fit base model and variogram on residuals ----
model_base <- lm(ndvi ~ elevation + southness + slope, data = data_base)
hat_beta <- coef(model_base)

res_df <- data.frame(residuals = residuals(model_base))
coords <- as.matrix(data_base[, c("lon", "lat")])
res_sp <- SpatialPointsDataFrame(coords = coords, data = res_df)

vmodel <- gstat::variogram(residuals ~ 1, res_sp)

v.fit = fit.variogram(vmodel, vgm(c( "Exp")), fit.method=7, fit.kappa = TRUE)

v.type <- as.character(v.fit$model[2])

# Parameters for the model 
nugget_sill = v.fit$psill[v.fit$model=="Nug"]
matern_sill = v.fit$psill[v.fit$model!="Nug"]
matern_range = v.fit$range[v.fit$model!="Nug"] # Range
matern_smoothness = v.fit$kappa[v.fit$model!="Nug"]  # Smoothness  

simulate_real_data <- function(i, data_used, beta_hat, coord_mat, nugget, sill, range) {
  n <- nrow(coord_mat)
  dist_mat <- fields::rdist(coord_mat, coord_mat)
  sigma <- nugget * diag(n) + sill * exp(-dist_mat / range)
  # Numerical stabilization in case covariance is near-singular.
  sigma <- sigma + diag(1e-8, n)
  estoc <- as.numeric(MASS::mvrnorm(1, mu = rep(0, n), Sigma = sigma))
  y_sim <- beta_hat[1] +
    beta_hat[2] * data_used$elevation +
    beta_hat[3] * data_used$southness +
    beta_hat[4] * data_used$slope +
    estoc

  data.frame(
    ndvi = y_sim,
    elevation = data_used$elevation,
    southness = data_used$southness,
    slope = data_used$slope,
    lon = data_used$lon,
    lon_0 = match(data_used$lon, sort(unique(data_used$lon)))-1,
    lat = data_used$lat,
    lat_0 = match(data_used$lat, sort(unique(data_used$lat)))-1,
    error = estoc,
    sim = i
  )
}

# ---- 2) Bootstrap simulations ----
sims_list <- lapply(
  seq_len(n_sims),
  simulate_real_data,
  data_used = data_base,
  beta_hat = hat_beta,
  coord_mat = coords,
  nugget = nugget_sill,
  sill = matern_sill,
  range = matern_range
)
all_data <- do.call(rbind, sims_list)

# data2 <- all_data%>% filter(sim==2)
# 
# ggplot(data2, aes(lon, lat)) +
#   geom_tile(aes( fill = ndvi) )+
#   scale_fill_viridis(discrete ='FALSE',option = "D")+
#   theme_minimal()+
#   theme(legend.position = "none")

# ---- 3) SAC-based buffer candidate selection ----
#compute spatial correlation
Nrow<- length(unique(all_data$lon))
Ncol<- length(unique(all_data$lat))

correl <- function(all_data, lags) {
  X=matrix(0, nrow=Nrow, ncol=Ncol)
  
  sorted_lat <- sort(unique(all_data$lat))
  sorted_lon <- sort(unique(all_data$lon))
  
  for (i in 1:Nrow) {
    for (j in 1:Ncol) {
      X[i,j]=all_data$residuals[all_data$lon==sorted_lon[i]  & all_data$lat==sorted_lat[j]]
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
  
  for (k in lags) {
    # correlations for vertical direction
    Yp <- Y[1:(n-k), 1:m]
    Yij <- Y[(k+1):n,1:m]
    nb <- (n - k) * m
    cov <- sum(Yij * Yp) / nb
    cor_vertical[k,1] <- cov / var
  }
  
  for (k in lags) {
    # correlations for horizontal direction
    Yp <- Y[1:n, 1:(m-k)]
    Yij <- Y[1:n,(k+1):m]
    nb <- n * (m-k)
    cov <- sum(Yij * Yp) / nb
    cor_horizontal[k,1] <- cov / var
  }
  
  
  for (k in lags) {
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

get_residuals_real <- function(data_used) {
  ols <- lm(ndvi ~ elevation + southness + slope, data = data_used)
  data.frame(residuals = residuals(ols), lon = data_used$lon, lat = data_used$lat)
}

x_vals <- sort(unique(data_base$lon))
y_vals <- sort(unique(data_base$lat))
max_lag <- min(20, length(x_vals) - 1, length(y_vals) - 1)
lags <- seq(1, max_lag)

residuals_list <- lapply(sims_list, get_residuals_real)
cor_list <- lapply(residuals_list, correl, lags = lags)

sac_summary <- bind_rows(cor_list, .id = "sim_id") %>%
  group_by(lags) %>%
  summarize(mean_sac_vertical = mean(sac_horizontal, na.rm = TRUE), .groups = "drop") %>%
  mutate(sac_0_1 = abs(mean_sac_vertical - target_sac))

h_idx <- which.min(sac_summary$sac_0_1[1:10])
h_sac <- sac_summary$lags[h_idx]
left_idx <- max(1, h_idx - window_left)
right_idx <- min(nrow(sac_summary), h_idx + window_right)
lags_bootstrap <- sac_summary$lags[left_idx:right_idx]

# Plot SAC 0.1 buffer 
ggplot(sac_summary)+
  geom_line( aes(x=lags, y=mean_sac_vertical), color="black", size=1)+
  geom_vline(aes(xintercept= h_sac ,color='Lag with SAC closest to 0.1'), size=1) +
  scale_y_continuous(limits = c(-0.1,1))+
  xlab("h")+
  ylab("Average vertical SAC")+
  theme_minimal()+
  theme(legend.title = element_blank())+
  ggtitle(" ")

# Buffer
buffer_list <- lags_bootstrap

# ---- 4) Bootstrap-based SLOO with candidate buffers ----
cl <- makeCluster(n_cores)
registerDoParallel(cl)

start_time <- Sys.time()

cv_results <- foreach(i = seq_len(n_sims), .combine = rbind, .packages = c("dplyr", "fields")) %dopar% {
  data_used <- sims_list[[i]]
  n <- nrow(data_used)
  data_used$id <- seq_len(n)

  ideal_pred <- all_data[all_data$sim != i, ]
  model_i <- lm(ndvi ~ elevation + southness + slope, data = data_used)
  pred_i <- predict(model_i, ideal_pred)
  mse_ideal <- mean((pred_i - ideal_pred$ndvi)^2)

  centers <- sample(seq_len(n), size = floor(n * p_subsample), replace = FALSE)

  loo_by_buffer <- data.frame(Model = "LM")
  for (dist_buffer in buffer_list) {
    center_errors <- rep(NA_real_, length(centers))
    for (k_idx in seq_along(centers)) {
      k <- centers[k_idx]
      test_data <- data_used[k, , drop = FALSE]
      foo_dist <- rdist(
        as.matrix(data_used[, c("lon_0", "lat_0")]),
        as.matrix(test_data[, c("lon_0", "lat_0")])
      )
      keep <- as.vector(foo_dist > dist_buffer)
      keep[k] <- FALSE
      train_data <- data_used[keep, , drop = FALSE]
      if (nrow(train_data) < 10) next
      model_k <- lm(ndvi ~ elevation + southness + slope, data = train_data)
      center_errors[k_idx] <- predict(model_k, test_data) - test_data$ndvi
    }
    loo_by_buffer[[paste0("MSE.LOO.", dist_buffer)]] <- mean(center_errors^2, na.rm = TRUE)
  }

  data.frame(SIM = i, mse.ideal = mse_ideal, loo_by_buffer)
}

stopCluster(cl)
end_time <- Sys.time()

meta <- data.frame(
  n_sims = n_sims,
  p_subsample = p_subsample,
  target_sac = target_sac,
  h_sac_cells = h_sac,
  runtime_minutes = as.numeric(difftime(end_time, start_time, units = "mins"))
)

write.csv(
  cv_results,
  file.path(output_dir, "Results_MSE_bootstrap_real_data_SLOO.csv"),
  row.names = FALSE
)
write.csv(
  sac_summary,
  file.path(output_dir, "SAC_summary_real_data.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(lags_bootstrap = lags_bootstrap, buffer_distance = buffer_list),
  file.path(output_dir, "buffer_candidates_real_data.csv"),
  row.names = FALSE
)
write.csv(
  meta,
  file.path(output_dir, "run_metadata_real_data.csv"),
  row.names = FALSE
)

message("Finished bootstrap SLOO on real data.")
