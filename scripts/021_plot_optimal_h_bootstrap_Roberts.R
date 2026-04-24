
library(tidyverse)


## LOAD ALL SLOO Results ----
files <- list.files("Results/bootstrap/Roberts_data")


setwd("C:/Users/crist/OneDrive/Documents/Nuevas_simulaciones/Results/bootstrap/Roberts_data")


ldf <- lapply(files[grepl('MSE_', files)], read.csv)

names(ldf)<-files[grepl('MSE_', files)]

setwd("C:/Users/crist/OneDrive/Documents/Nuevas_simulaciones")

for (i in 1:10){
  
  all_results <- ldf[[i]]
  
  index <-  sub(".*sim(\\d+)gstat.*", "\\1", names(ldf)[i])
  

  
  
  all_results_sq_diff <- all_results %>% 
    pivot_longer(cols = starts_with("MSE.LOO"), names_to="buffer", values_to="MSE.LOO") %>%
    mutate(buffer=str_replace_all(buffer,"MSE.LOO.", ""),
           SQ_diff=(MSE.LOO-mse.ideal)^2)%>% 
    dplyr::select( buffer, SQ_diff)%>%
    group_by(buffer)%>%
    mutate(SS=mean(SQ_diff))%>%
    dplyr::select(-SQ_diff)%>%
    distinct()%>%
    ungroup()%>%
    mutate(minSS= min(SS))%>%
    mutate(OptBuffer=ifelse(minSS==SS, buffer,NA))
  
  
  optBuffer <- as.numeric(all_results_sq_diff%>%filter( !is.na(OptBuffer))%>%select(OptBuffer))
  
  
  p1 <-ggplot(all_results_sq_diff)+
    geom_line( aes(x=as.numeric(buffer), y=SS), color="black", size=1)+
    geom_point(aes(x=optBuffer, y=minSS ,color='Optimal buffer'), size=2) +
    theme_minimal()+
    theme(legend.title = element_blank())+
    labs( x="h", y=expression(widehat(L[h])))+
    scale_color_manual(
      values = c( "red", "darkblue"),labels = c(expression(h[bootstrap]^"*")))
  
  ggsave(paste0("plots/bootstrap_optimal_h_Roberts_sim",index ,".png"), width = 6, height = 5)
  print(paste("optimal buffer is", optBuffer))
  
}


# Barplot 
plotdata1 <- data.frame(h_bootstrap = c( 0.061224, 0.061224,	0.04081633,
                                        0.04081633, 	0.04081633,
                                        0.04081633,0.061224,
                                       0.102041, 0.061224, 0.081632,
                                       0.102041,0.061224), 
                       h_star = c(0.081632))


# Compute a scaling factor to match the y-axis scales
# (you may want to adjust this manually depending on your actual data)
max_hist <- max(table(cut(plotdata1$h_bootstrap, breaks = seq(0, 0.2, by = 0.01))))
max_line <- max(plotdata$SS)
scale_factor <- max_hist / max_line

ggplot(plotdata1) +
  # Histogram on the left y-axis
  geom_histogram(aes(x = h_bootstrap), binwidth = 0.01, fill = "gray80", color = "black") +
  
  # Line on the right y-axis (rescaled)
  geom_line(
    data = plotdata,
    aes(x = as.numeric(buffer), y = SS * scale_factor),
    color = "black",
    size = 1
  ) +
  
  # Vertical line for h_star
  geom_vline(aes(xintercept = h_star), color = "red", linetype = "dashed") +
  
  # Left and right axes
  scale_y_continuous(
    name = "Bootstrap count",
    sec.axis = sec_axis(~ . / scale_factor, name = expression(widehat(L)(h)))
  ) +
  
  labs(x = expression(h[I]^"*")) +
  xlim(0, 0.2) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.title = element_text(size = 16, face = "bold"),
    legend.position = "none"
  )


ggsave(paste0("plots/barplot_roberts_ss.png"), width = 10, height = 10)  



