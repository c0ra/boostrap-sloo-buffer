# General information ----
# Description: Plots for finding optimal buffer size and its relationship with SAC after removing 
# Author: Cristina Olimpia Chavez Chong
# ORCID ID:0000-0002-2719-9246
# Date: 15 december 2023
#
#
#
library(ggpubr)
library(tidyverse)
library(reshape)


gridsize = c(50L, 50L)
Xvec <- seq(0, 1, len = gridsize[1])
Yvec <- seq(0, 1, len = gridsize[2])
grd <- expand.grid(Y = Yvec, X = Xvec)
lon <- grd$X
lat <- grd$Y

load("data/Roberts/Complete simulated data Ecography paper 100sim.Rdata")


##LOAD SAC RESULTS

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


# Determine interval to search for optimal buffer by selecting a vicinity of h_{SAC=0.1}----
residuals <- lapply(sim.data, get_residuals)


# compute correlations using custom function
lags <- Xvec
cor <-lapply(residuals, correl, lags=lags)


# find h_{SAC=0.1}
temp <- melt(cor, id.vars=c("sac_vertical","sac_horizontal", "sac_diagonal", "lags"))%>%
  group_by(lags)%>%mutate(mean_sac_vertical=mean(sac_vertical),
                          mean_sac_horizontal=mean(sac_horizontal),
                          mean_sac_diagonal=mean(sac_diagonal))%>%
  dplyr::select(lags, mean_sac_vertical, mean_sac_horizontal, mean_sac_diagonal)



write_csv(x = temp,
          file =paste0("Results/Roberts_data/Spatial_autocorrelation_60x80_in_vertical_horizontal_and_diagonal_directions_sims_100_Roberts.csv"))


temp <- read.csv("Results/Roberts_data/Spatial_autocorrelation_60x80_in_vertical_horizontal_and_diagonal_directions_sims_100_Roberts.csv")

## LOAD ALL SLOO Results ----
all_results<-read_csv("Results/Roberts_data/Results_MSE_for_all_simulations_50x50_ideal_sloo_sims_100_1_20_Roberts.csv")





## Compute squared differences

all_results_sq_diff <- all_results %>% 
  pivot_longer(cols = starts_with("MSE.LOO"), names_to="buffer", values_to="MSE.LOO") %>%
  mutate(buffer=str_replace_all(buffer,"MSE.LOO.", ""),
         SQ_diff=(MSE.LOO-mse.ideal)^2)%>% 
  dplyr::select( buffer, SQ_diff)%>%
  group_by( buffer)%>%
  mutate(SS=mean(SQ_diff))%>%
  dplyr::select(-SQ_diff)%>%
  distinct()%>%
  ungroup()%>%
  mutate(minSS= min(SS))%>%
  mutate(OptBuffer=ifelse(minSS==SS, buffer,NA))

plotdata <- merge( all_results_sq_diff,temp, by.y=c( "lags"), by.x=c( "buffer"))


# Plots for selection criteria for best buffer ----


plot_buffer_sac_SS <-function(k){

  
  
  optBuffer <- as.numeric(plotdata%>%filter(!is.na(OptBuffer))%>%select(OptBuffer))
  x<- plotdata%>%mutate(buffer=as.numeric(buffer))%>%dplyr::select(buffer)%>%arrange(buffer)
  ycs <- plotdata%>%mutate(buffer=as.numeric(buffer))%>%arrange(buffer)%>%dplyr::select(mean_sac_horizontal)%>%as.vector()
  
  
  
  
  optBuffer_Vsac <- plotdata$mean_sac_horizontal[plotdata$SS==plotdata$minSS ]
  
  upper_bound <- plotdata%>%mutate(distance=abs(0.1-mean_sac_horizontal))%>%
    filter(distance==min(distance))%>%dplyr::select(buffer)%>%as.numeric()
  
  
  
  
  
  p1 <-ggplot(plotdata)+
    geom_line( aes(x=as.numeric(buffer), y=SS), color="black", size=1)+
    geom_vline(aes(xintercept=upper_bound ,color='Lag with SAC closest to 0.1'), size=1) +
    geom_vline(aes(xintercept=optBuffer,color='Optimal buffer'), size=1) +
    theme_minimal()+
    theme(legend.title = element_blank())+
    labs(title=bquote(list( x="h", y=expression(widehat(L)(h)))))
  
  
  
  
  p2 <-ggplot(plotdata)+
    geom_line( aes(x=as.numeric(buffer), y=mean_sac_horizontal), color="black", size=1)+
    geom_vline(aes(xintercept=optBuffer,color='Optimal buffer'), size=1) +
    geom_vline(aes(xintercept=upper_bound ,color='Lag with SAC closest to 0.1'), size=1) +
    geom_point(aes(x=optBuffer,
                   y=optBuffer_Vsac), size=2)+
    geom_text(aes(x=optBuffer+1, 
                  y=optBuffer_Vsac), 
              label=round(optBuffer_Vsac, digits=2))+
    scale_y_continuous(limits = c(-0.1,1))+
    xlab("h")+
    ylab("Average horizontal SAC")+
    theme_minimal()+
    theme(legend.title = element_blank())+
    ggtitle(" ")
  
  ggarrange(p1, p2, nrow=1, common.legend = TRUE, legend="bottom")}






optBuffer_1 <- as.numeric(plotdata%>%filter( !is.na(OptBuffer))%>%select(OptBuffer)%>%distinct())
x<- plotdata%>%mutate(buffer=as.numeric(buffer))%>%dplyr::select(buffer)%>%arrange(buffer)
ycs <- plotdata%>%mutate(buffer=as.numeric(buffer))%>%
  arrange(buffer)%>%dplyr::select(mean_sac_horizontal)%>%as.vector()




optBuffer_Vsac_1 <- unique(plotdata$mean_sac_horizontal[plotdata$SS==plotdata$minSS])

upper_bound_1 <- plotdata%>%mutate(distance=abs(0.10-mean_sac_horizontal))%>%
  filter(distance==min(distance))%>%dplyr::select(buffer)%>%distinct()%>%as.numeric()





p1 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=SS), color="black", size=1)+
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  theme_minimal()+
  theme(legend.title = element_blank())+
  labs( x="h", y=expression(widehat(L)(h)))+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h[0.5]), expression(h["*"])))



p2 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=mean_sac_horizontal), color="black", size=1)+
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_point(aes(x=optBuffer_1,
                 y=optBuffer_Vsac_1), size=2)+
  geom_text(aes(x=optBuffer_1+0.01, 
                y=optBuffer_Vsac_1), 
            label=round(optBuffer_Vsac_1, digits=2))+
  scale_y_continuous(limits = c(-0.5,1))+
  xlab("h")+
  ylab("Average horizontal SAC")+
  theme_minimal()+
  theme(legend.title = element_blank())+
  ggtitle(" ")+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h^0.1), expression(h["*"])))



ml<-ggarrange(p1, p2, nrow=1, ncol=2)

ggsave("plots/optimal_buffer_sac_Roberts.png", ml, width = 14, height = 10, units = "in")



library(tidyverse)
## LOAD ALL SLOO Results ----
all_results<-read_csv("Results/Roberts_data/Results_MSE_for_all_simulations_50x50_ideal_sbcv_sims_100_1_20_Roberts.csv")





## Compute squared differences

all_results_sq_diff <- all_results %>% 
  pivot_longer(cols = starts_with("RMSE.SBCV"), names_to="buffer", values_to="RMSE.SBCV") %>%
  mutate(buffer=str_replace_all(buffer,"RMSE.SBCV.", ""),
         SQ_diff=(RMSE.SBCV-mse.ideal)^2)%>% 
  filter(str_detect(buffer,"5x5"))%>%
  mutate(buffer=str_replace_all(buffer, "5x5.", ""))%>%
  dplyr::select( buffer, SQ_diff)%>%
  group_by( buffer)%>%
  mutate(SS=mean(SQ_diff))%>%
  dplyr::select(-SQ_diff)%>%
  distinct()%>%
  ungroup()%>%
  mutate(minSS= min(SS))%>%
  mutate(OptBuffer=ifelse(minSS==SS, buffer,NA))

plotdata <- merge( all_results_sq_diff,temp, by.y=c( "lags"), by.x=c( "buffer"))


# Plots for selection criteria for best buffer ----






optBuffer_1 <- as.numeric(plotdata%>%filter( !is.na(OptBuffer))%>%select(OptBuffer)%>%distinct())
x<- plotdata%>%mutate(buffer=as.numeric(buffer))%>%dplyr::select(buffer)%>%arrange(buffer)
ycs <- plotdata%>%mutate(buffer=as.numeric(buffer))%>%
  arrange(buffer)%>%dplyr::select(mean_sac_horizontal)%>%as.vector()




optBuffer_Vsac_1 <- unique(plotdata$mean_sac_horizontal[plotdata$SS==plotdata$minSS])

upper_bound_1 <- plotdata%>%mutate(distance=abs(0.10-mean_sac_horizontal))%>%
  filter(distance==min(distance))%>%dplyr::select(buffer)%>%distinct()%>%as.numeric()





p1 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=SS), color="black", size=1)+
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  theme_minimal()+
  theme(legend.title = element_blank())+
  labs( x="h", y=expression(widehat(L)(h)))+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h[0.5]), expression(h["*"])))



p2 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=mean_sac_horizontal), color="black", size=1)+
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_point(aes(x=optBuffer_1,
                 y=optBuffer_Vsac_1), size=2)+
  geom_text(aes(x=optBuffer_1+0.01, 
                y=optBuffer_Vsac_1), 
            label=round(optBuffer_Vsac_1, digits=2))+
  scale_y_continuous(limits = c(-0.5,1))+
  xlab("h")+
  ylab("Average horizontal SAC")+
  theme_minimal()+
  theme(legend.title = element_blank())+
  ggtitle(" ")+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h^0.1), expression(h["*"])))



ml<-ggarrange(p1, p2, nrow=1, ncol=2)

ggsave("plots/optimal_buffer_sac_Roberts_sbcv_5x5.png", ml, width = 14, height = 10, units = "in")






## Compute squared differences

all_results_sq_diff <- all_results %>% 
  pivot_longer(cols = starts_with("RMSE.SBCV"), names_to="buffer", values_to="RMSE.SBCV") %>%
  mutate(buffer=str_replace_all(buffer,"RMSE.SBCV.", ""),
         SQ_diff=(RMSE.SBCV-mse.ideal)^2)%>% 
  filter(str_detect(buffer,"10x10"))%>%
  mutate(buffer=str_replace_all(buffer, "10x10.", ""))%>%
  dplyr::select( buffer, SQ_diff)%>%
  group_by( buffer)%>%
  mutate(SS=mean(SQ_diff))%>%
  dplyr::select(-SQ_diff)%>%
  distinct()%>%
  ungroup()%>%
  mutate(minSS= min(SS))%>%
  mutate(OptBuffer=ifelse(minSS==SS, buffer,NA))

plotdata <- merge( all_results_sq_diff,temp, by.y=c( "lags"), by.x=c( "buffer"))


# Plots for selection criteria for best buffer ----





optBuffer_1 <- as.numeric(plotdata%>%filter( !is.na(OptBuffer))%>%select(OptBuffer)%>%distinct())
x<- plotdata%>%mutate(buffer=as.numeric(buffer))%>%dplyr::select(buffer)%>%arrange(buffer)
ycs <- plotdata%>%mutate(buffer=as.numeric(buffer))%>%
  arrange(buffer)%>%dplyr::select(mean_sac_horizontal)%>%as.vector()




optBuffer_Vsac_1 <- unique(plotdata$mean_sac_horizontal[plotdata$SS==plotdata$minSS])

upper_bound_1 <- plotdata%>%mutate(distance=abs(0.10-mean_sac_horizontal))%>%
  filter(distance==min(distance))%>%dplyr::select(buffer)%>%distinct()%>%as.numeric()





p1 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=SS), color="black", size=1)+
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  theme_minimal()+
  theme(legend.title = element_blank())+
  labs( x="h", y=expression(widehat(L)(h)))+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h[0.5]), expression(h["*"])))



p2 <-ggplot(plotdata)+
  geom_line( aes(x=as.numeric(buffer), y=mean_sac_horizontal), color="black", size=1)+
  geom_vline(aes(xintercept=optBuffer_1,color='Optimal buffer'), size=1) +
  geom_vline(aes(xintercept=upper_bound_1 ,color='Lag with SAC closest to 0.10'), size=1) +
  geom_point(aes(x=optBuffer_1,
                 y=optBuffer_Vsac_1), size=2)+
  geom_text(aes(x=optBuffer_1+0.01, 
                y=optBuffer_Vsac_1), 
            label=round(optBuffer_Vsac_1, digits=2))+
  scale_y_continuous(limits = c(-0.5,1))+
  xlab("h")+
  ylab("Average horizontal SAC")+
  theme_minimal()+
  theme(legend.title = element_blank())+
  ggtitle(" ")+
  scale_color_manual(
    values = c("darkblue", "red"))+
  theme(legend.position  = "none")
# ,labels = c(expression(h^0.1), expression(h["*"])))



ml<-ggarrange(p1, p2, nrow=1, ncol=2)

ggsave("plots/optimal_buffer_sac_Roberts_sbcv_10x10.png", ml, width = 14, height = 10, units = "in")










