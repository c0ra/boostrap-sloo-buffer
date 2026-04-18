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
window_left <- 7
window_right <- 7
input_file <- "data/real_data_df_final.rds"
output_dir <- "Results/bootstrap"

# Covariance model used for simulation
cov_model <- "Sph"   # choose among "Exp", "Sph", "Gau"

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

# ---- 1) Fit base model on original data ----
model_base <- lm(ndvi ~ elevation + southness + slope, data = data_base)
hat_beta <- coef(model_base)

# ---- 2) Compute SAC on ORIGINAL-DATA residuals ----
get_residuals_real <- function(data_used) {
  ols <- lm(ndvi ~ elevation + southness + slope, data = data_used)
  data.frame(
    residuals = residuals(ols),
    lon = data_used$lon,
    lat = data_used$lat
  )
}

Nrow <- length(unique(data_base$lon))
Ncol <- length(unique(data_base$lat))

correl <- function(all_data, lags) {
  X <- matrix(0, nrow = Nrow, ncol = Ncol)
  
  sorted_lat <- sort(unique(all_data$lat))
  sorted_lon <- sort(unique(all_data$lon))
  
  for (i in 1:Nrow) {
    for (j in 1:Ncol) {
      X[i, j] <- all_data$residuals[
        all_data$lon == sorted_lon[i] & all_data$lat == sorted_lat[j]
      ]
    }
  }
  
  n <- nrow(X)
  m <- ncol(X)
  moy <- mean(X)
  var <- sum(X * X) / (n * m) - moy * moy
  
  n_lags <- length(lags)
  Y <- X - moy
  cor_vertical <- matrix(0, nrow = n_lags, ncol = 1)
  cor_horizontal <- matrix(0, nrow = n_lags, ncol = 1)
  cor_diagonal <- matrix(0, nrow = n_lags, ncol = 1)
  
  for (k in lags) {
    # vertical direction
    Yp <- Y[1:(n - k), 1:m]
    Yij <- Y[(k + 1):n, 1:m]
    nb <- (n - k) * m
    cov <- sum(Yij * Yp) / nb
    cor_vertical[k, 1] <- cov / var
  }
  
  for (k in lags) {
    # horizontal direction
    Yp <- Y[1:n, 1:(m - k)]
    Yij <- Y[1:n, (k + 1):m]
    nb <- n * (m - k)
    cov <- sum(Yij * Yp) / nb
    cor_horizontal[k, 1] <- cov / var
  }
  
  for (k in lags) {
    # diagonal direction
    Yp <- Y[1:(n - k), 1:(m - k)]
    Yij <- Y[(k + 1):n, (k + 1):m]
    nb <- (n - k) * (m - k)
    cov <- sum(Yij * Yp) / nb
    cor_diagonal[k, 1] <- cov / var
  }
  
  tibble(
    lags = lags,
    sac_vertical = cor_vertical,
    sac_horizontal = cor_horizontal,
    sac_diagonal = cor_diagonal
  )
}

x_vals <- sort(unique(data_base$lon))
y_vals <- sort(unique(data_base$lat))
max_lag <- min(20, length(x_vals) - 1, length(y_vals) - 1)
lags <- seq(1, max_lag)

residuals_original <- get_residuals_real(data_base)
cor_original <- correl(residuals_original, lags = lags)

sac_summary <- cor_original %>%
  group_by(lags) %>%
  summarize(
    mean_sac_vertical = mean(sac_vertical, na.rm = TRUE),
    mean_sac_horizontal = mean(sac_horizontal, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(sac_0_1 = abs(mean_sac_vertical - target_sac))

# Select h_sac from ORIGINAL data
h_sac <- sac_summary$lags[
  which.min(abs(sac_summary$mean_sac_vertical - target_sac))
]

left_idx <- max(1, h_sac - window_left)
right_idx <- min(nrow(sac_summary), h_sac + window_right)
buffer_list <- sac_summary$lags[left_idx:right_idx]

# Optional SAC plot
ggplot(sac_summary) +
  geom_line(aes(x = lags, y = mean_sac_vertical), color = "black", linewidth = 1) +
  geom_line(aes(x = lags, y = mean_sac_horizontal), color = "grey50", linewidth = 1) +
  geom_hline(yintercept = target_sac, linetype = "dashed", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = h_sac, linetype = "dashed", color = "black", linewidth = 0.6) +
  scale_y_continuous(limits = c(-0.1, 1)) +
  labs(
    x = "h",
    y = "Average SAC"
  ) +
  theme_minimal()

# ---- 3) Fit variogram on original-data residuals ----
res_sp <- SpatialPointsDataFrame(
  coords = as.matrix(data_base[, c("lon", "lat")]),
  data = data.frame(residuals = residuals(model_base))
)

vmodel <- gstat::variogram(residuals ~ 1, res_sp)
v.fit <- fit.variogram(vmodel, vgm(cov_model), fit.method = 7, fit.kappa = TRUE)

v.type <- as.character(v.fit$model[2])

nugget_sill <- v.fit$psill[v.fit$model == "Nug"]
struct_sill <- v.fit$psill[v.fit$model != "Nug"]
struct_range <- v.fit$range[v.fit$model != "Nug"]

if (length(nugget_sill) == 0) nugget_sill <- 0

# ---- 4) General covariance function ----
make_covariance_matrix <- function(dist_mat, nugget, sill, range,
                                   model = c("Exp", "Sph", "Gau"),
                                   eps = 1e-8) {
  model <- match.arg(model)
  
  cor_mat <- switch(
    model,
    Exp = exp(-dist_mat / range),
    Sph = {
      u <- dist_mat / range
      ifelse(dist_mat < range,
             1 - 1.5 * u + 0.5 * u^3,
             0)
    },
    Gau = exp(-(dist_mat / range)^2)
  )
  
  sigma <- nugget * diag(nrow(dist_mat)) + sill * cor_mat
  sigma <- sigma + diag(eps, nrow(dist_mat))
  
  sigma
}

simulate_real_data <- function(i, data_used, beta_hat, coord_mat,
                               nugget, sill, range,
                               cov_model = c("Exp", "Sph", "Gau")) {
  cov_model <- match.arg(cov_model)
  
  n <- nrow(coord_mat)
  dist_mat <- fields::rdist(coord_mat, coord_mat)
  
  sigma <- make_covariance_matrix(
    dist_mat = dist_mat,
    nugget = nugget,
    sill = sill,
    range = range,
    model = cov_model
  )
  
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
    lon_0 = match(data_used$lon, sort(unique(data_used$lon))) - 1,
    lat = data_used$lat,
    lat_0 = match(data_used$lat, sort(unique(data_used$lat))) - 1,
    error = estoc,
    sim = i
  )
}

# ---- 5) Bootstrap simulations ----
sims_list <- lapply(
  seq_len(n_sims),
  simulate_real_data,
  data_used = data_base,
  beta_hat = hat_beta,
  coord_mat = as.matrix(data_base[, c("lon", "lat")]),
  nugget = nugget_sill,
  sill = struct_sill,
  range = struct_range,
  cov_model = cov_model
)

all_data <- do.call(rbind, sims_list)

# ---- 6) Bootstrap-based SLOO with candidate buffers ----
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
  covariance_model = cov_model,
  fitted_variogram_model = v.type,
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
  data.frame(lags_bootstrap = buffer_list, buffer_distance = buffer_list),
  file.path(output_dir, "buffer_candidates_real_data.csv"),
  row.names = FALSE
)
write.csv(
  meta,
  file.path(output_dir, "run_metadata_real_data.csv"),
  row.names = FALSE
)

message("Finished bootstrap SLOO on real data.")