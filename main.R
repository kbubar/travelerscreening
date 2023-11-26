# Project: Fundamental limit to the effectiveness of traveler screening with molecular test
# Code written by Kate Bubar

# _____________________________________________________________________
# SET UP ----
# helper file of functions, libraries
# _____________________________________________________________________
setwd("~/Documents/Research/Traveler Screening/travelerscreening")
library(ggplot2)
library(reshape2)
library(gridExtra)
library(poisson)
library(dplyr)
library(truncnorm)

source("helpers.R")

failure_rate <- 0

# Choose a pathogen: "SARS-CoV-1", "SARS-CoV-2" (wildtype), "Ebola", "influenza"
this_pathogen <- "influenza"

# Choose how many VL to simulate
num_draws <- 5000

# _____________________________________________________________________
# INITIALIZE PATHOGEN ----
# R0: basic reproduction number
# k: dispersion parameter
# r: exponential growth rate
# generation interval: time from infection to transmission event
# time first detectable: time first detectable by PCR (VL crosses LOD)
# time of peak VL:
# peak VL:
# start of infectiousness (viral shedding):
# end of infectiousness (viral shedding)
# time to hospitalization
# clearance time
# PCR LOD
#
# all time units with respect to exposure time
# _____________________________________________________________________
source("get_pathogen_param.R")

# inf_threshold_vec <- c(6.5) #, 5.2, 5.4, 5.6, 5.8, 6, 6.2, 6.4, 6.6)
#infectious_threshold <- 6.5
ptm <- proc.time()

df <- data.frame(matrix(nrow = num_draws*3, ncol = 3))
colnames(df) <- c("ID", "x", "y")

counter <- 1
for (i in 1:num_draws){
  # df$x is the time points of VL trajectory, df$y is the corresponding VL value at those time points
  df$x[counter] <- t_detect[i]
  df$x[counter+1] <- t_peak[i] 
  df$x[counter+2] <- t_clearance[i]
  
  df$y[counter] <- LOD_PCR
  df$y[counter+1] <- peak_VL[i]
  df$y[counter+2] <- LOD_PCR
  
  df$ID[counter] <- i-1
  df$ID[counter+1] <- i-1
  df$ID[counter+2] <- i-1
  
  counter <- counter + 3
}

# Plot VL over infection age
ggplot() +
  geom_line(aes(x = df$x, y = df$y, group = df$ID), linewidth = 0.5, color = "darkgray", alpha = 0.1) +
  geom_line(aes(x = c(mean(t_detect), mean(t_peak), mean(t_clearance)), y = c(LOD_PCR, mean(peak_VL), LOD_PCR)), linewidth = 1, color = "darkmagenta") +
  geom_hline(aes(yintercept = infectious_threshold), alpha = 0.6, linetype = "dashed") +
  geom_hline(aes(yintercept = LOD_PCR), alpha = 0.6, linetype = "dashed") +
  #geom_vline(aes(xintercept = this_t_start_inf)) +
  #geom_vline(aes(xintercept = this_t_end_inf)) +
  ylab("Viral genetic material\n(log10 copies/mL)") +
  xlab("Time since exposure (days)") +
  scale_y_continuous(expand = c(0, 0), lim = c(0, 12)) +
  scale_x_continuous(expand = c(0, 0), lim = c(0, 80)) +
  ggtitle(this_pathogen) +
  theme_niwot_lined() +
  theme(legend.position = "none")

# _____________________________________________________________________
# OLD -- CALCULATE Rd over infection age ####
# _____________________________________________________________________

# columns = c(infection age, individual 1 Rd, individual 2 Rd, ...)
# df_Rd <- data.frame(matrix(nrow = length(time_vec), ncol = (num_draws + 1)))
# df_Rd[, 1] <- time_vec

# Timing: slow
# loop over the number of people
# SARS-1: 7 minutes, 2,000 -- with long t_vec
# SARS-2: 1 minute, 2,000
# Ebola: 15 seconds, 2,000

# ptm <- proc.time()
# for (ii in 1:num_draws) {
#   this_t_start_inf <- t_start_inf[ii]
#   this_t_detect <- t_detect[ii]
#   this_t_peak <- t_peak[ii]
#   this_peak_VL <- peak_VL[ii]
#   this_t_end_inf <- t_end_inf[ii]
#   this_t_duration <- t_duration[ii]
# 
#   # compute and store Rd over infection age for individual ii
#   this_Rd_vec <- calculate_R_d(time_vec)
#   df_Rd[, ii+1] <- this_Rd_vec
#   
#   # To draw Rd from neg. binomial, note: Rd doesn't decrease in this implementation!
#     # this_R0 <- rnbinom(1, size = k, prob = 1/(1+R0/k))
#     # df_Rd[, ii+1] <- rep(this_R0, length(time_vec))
# }
# proc.time() - ptm
# 
# 
# df_Rd_plot <- melt(df_Rd, id = "X1")
# 
# # Plot Rd over infection age
# ggplot() +
#   geom_line(aes(x = df_Rd_plot$X1, y = df_Rd_plot$value, group = df_Rd_plot$variable), alpha = 0.1, color = "grey80", linewidth = 0.5) +
#   geom_hline(aes(yintercept = R0), alpha = 0.6, linetype = "dashed") +
#   #geom_vline(aes(xintercept = mean_hosp)) +
#   xlab("Infection age") +
#   ylab("R_d") +
#   theme_niwot() +
#   scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +
#   scale_x_continuous(expand = c(0, 0), lim = c(0, max_t))

# _____________________________________________________________________
# SIMULATE infection age distribution, realized Rds | infection age at travel and testing ####
# Use the inverse cdf method to draw individual infection ages
# _____________________________________________________________________

infection_ages <- c()
Ris <- rep(0, num_draws) # ind. Rd | infection age at travel
Rds <- rep(0, num_draws) # ind. Rd | infection age at travel
Rds_test  <- rep(0, num_draws)
is_test_neg  <- rep(0, num_draws)

# Timing: very fast
ptm <- proc.time()
for (ii in 1:(num_draws)) {
  # infection age distribution
  u <- runif(1, 0, 1)
  this_infection_age <- round(-log(1 - (1-exp(-R0))*u)/(R0/t_duration[ii])) 
  infection_ages <- c(infection_ages, this_infection_age)
  
  # individual Rd | infection age at travel
  # this_index_ind <- which(df_Rd$X1 == round(this_infection_age)) # OLD
  # Rds[ii] <- df_Rd[this_index_ind, ii+1] # OLD
  
  this_t_start_inf <- t_start_inf[ii]
  this_t_detect <- t_detect[ii]
  this_t_peak <- t_peak[ii]
  this_peak_VL <- peak_VL[ii]
  this_t_end_inf <- t_end_inf[ii]
  this_t_duration <- t_duration[ii]
  this_t_clearance <- t_clearance[ii]
  
  #
  this_Ri <- calculate_R_d(0)
  Ris[ii] <- this_Ri
  
  # compute and store Rd over infection age for individual ii
  this_Rd <- calculate_R_d(this_infection_age)
  Rds[ii] <- this_Rd
  
  # would they be caught with a screening program?
  is_test_neg[ii] <- calculate_prob_neg(this_infection_age) # Use rbinom(1, 1, calculate_prob_neg(infection_ages[ii])) if failure rate > 0, 0 == test is positive, 1 == test is negative
  Rds_test[ii] <- is_test_neg[ii]*Rds[ii] # if test is positive, set Rds_test to 0 (Rd after testing)
}
proc.time() - ptm

#cat("% of travelers caught:", ((num_draws - sum(is_test_neg))/num_draws)*100) 
cat(((num_draws - sum(is_test_neg))/num_draws)*100, "\n") 

ggplot() +
  geom_histogram(aes(Rds), boundary = 0, bins = 40, alpha = 1, fill = "grey80",  col = "grey60") +
  geom_histogram(aes(x = Rds[!is_test_neg], y = after_stat(count)), boundary = 0, bins = 40, fill = "#DE6E4B", col = "grey60") + # 
  xlab("Individual R_d") +
  scale_x_continuous(expand = c(0, 0), lim = c(0, NA)) +
  scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +
  theme_niwot_lined() 
#geom_vline(aes(xintercept = mean(Rds))) + 
#geom_vline(aes(xintercept = mean(Rds[!is_test_neg])))

# _____________________________________________________________________
# COMPARE individual R0 with AUC method to Neg Binom ####
# _____________________________________________________________________

neg_binom_R0 <- rnbinom(num_draws, size = k, prob = 1/(1+R0/k))
# Ris is the vector of individual R0 using AUC method

ggplot() +
  geom_histogram(aes(x = Ris), boundary = 0, alpha = 0.5) +
  geom_histogram(aes(x = neg_binom_R0), boundary = 0, fill = "red", alpha = 0.5) +
  #geom_histogram(aes(x = AUC), boundary = 0, fill = "green", alpha = 0.5) +
  scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +
  scale_x_continuous(expand = c(0, 0), lim = c(0, 30)) +
  theme_niwot() +
  ggtitle(paste0(this_pathogen, " ,inf. threshold = ", round(infectious_threshold, 1))) +
  xlab("R0")

# _____________________________________________________________________
# MAKE figure with example VL and Rd distribution ####
# _____________________________________________________________________
plot_VL <- ggplot() +
  geom_line(aes(x = df$x[1:100], y = df$y[1:100], group = df$ID[1:100]), size = 0.7, color = "darkgray", alpha = 0.2) +
  geom_hline(aes(yintercept = infectious_threshold), alpha = 0.6, linetype = "dashed") + 
  geom_hline(aes(yintercept = LOD_PCR), alpha = 0.6, linetype = "dashed") + 
  #geom_vline(aes(xintercept = this_t_start_inf)) + 
  #geom_vline(aes(xintercept = this_t_end_inf)) + 
  ylab("Viral genetic material\n(log10 copies/mL)") + 
  xlab("Time since exposure (days)") + 
  scale_y_continuous(expand = c(0, 0), lim = c(0, 12)) + 
  scale_x_continuous(expand = c(0, 0), lim = c(0, 45)) + 
  ggtitle(this_pathogen) + 
  theme_niwot_lined() + 
  theme(legend.position = "none")

plot_hist <- ggplot() +
  geom_histogram(aes(Rds), boundary = 0, bins = 20, alpha = 1, fill = "grey80",  col = "grey60") +
  geom_histogram(aes(x = Rds[as.logical(is_test_neg)], y = after_stat(count)), boundary = 0, bins = 20, alpha = 1, fill = "darkmagenta", col = "grey60") + #
  xlab("Travelers' transmission potential\nat the destination, (   )") +
  ggtitle(paste0(((num_draws - sum(is_test_neg))/num_draws)*100, "% of travelers caught")) +
  scale_x_continuous(expand = c(0, 0), lim = c(0, 20)) +
  scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +#, labels = c("0", "", "200", "", "400", "")) +
  theme_niwot_lined() 


# make width the same for infection age dist and Rd over infection age
g1 <- ggplotGrob(plot_VL)
g2 <- ggplotGrob(plot_hist)
maxWidth = grid::unit.pmax(g1$widths[2:5], g2$widths[2:5])
g1$widths[2:5] <- as.list(maxWidth)
g2$widths[2:5] <- as.list(maxWidth)

maxHeight = grid::unit.pmax(g1$heights[2:10], g2$heights[2:10])
g1$heights[2:10] <- as.list(maxHeight)
g2$heights[2:10] <- as.list(maxHeight)

# export PDF 6.5 inch wide, 2.5 inch tall
grid.arrange(g1, g2, nrow = 1, widths = unit(c(90, 90), c("mm", "mm")), heights = unit(c(70), c("mm")))

# _____________________________________________________________________
# CALCULATE extinction probability ####
# to calculate, only need R0 and k
# _____________________________________________________________________
f <- function(s0) {s0 - (1 + (R0/k)*(1-s0))^(-k)}

s0 <- uniroot(f, lower = 0.01, upper = 0.99)$root

# sd is the long term extinction probability where the initial infection has Rd and everyone else has R0
sd_notest <- exp(-Rds*(1-s0))
sd_test <- exp(-Rds_test*(1-s0))

# qd is the probability an infected traveler causes an outbreak
qd_notest <- 1 - sd_notest
qd_test <- 1 - sd_test

# _____________________________________________________________________
# COMPUTE number of infected travelers required to trigger an outbreak ####
# _____________________________________________________________________
num_sims <- 20000
threshold <- 0.9
num_trigger_vec_notest <- rep(0, num_sims)

# number to trigger an outbreak without testing
for (i in 1:num_sims) {
  num_trigger <- 0
  prob_total <- 0
  prob_previouslyfailed <- 1
  
  while (prob_total < threshold){
    index <- floor(runif(1, min = 1, max = num_draws)) # randomly sample a person
    this_qd <- qd_notest[index]
    
    prob_total <- 1 - (1 - this_qd)*prob_previouslyfailed
    prob_previouslyfailed <- prob_previouslyfailed * (1 - this_qd)
    num_trigger <- num_trigger + 1
  } 
  
  num_trigger_vec_notest[i] <- num_trigger
}

# number to trigger an outbreak with testing -- OUT OF THOSE TRAVELING
num_trigger_vec_test <- rep(0, num_sims)

qd_traveling <- qd_test[!is.na(qd_test)]

for (i in 1:num_sims) {
  num_trigger <- 0
  prob_total <- 0
  prob_previouslyfailed <- 1
  
  while (prob_total < threshold){
    index <- floor(runif(1, min = 1, max = length(qd_traveling)))
    this_qd <- qd_traveling[index]
    
    prob_total <- 1 - (1 - this_qd)*prob_previouslyfailed
    prob_previouslyfailed <- prob_previouslyfailed * (1 - this_qd)
    num_trigger <- num_trigger + 1
  } 
  
  num_trigger_vec_test[i] <- num_trigger
}

# number to trigger an outbreak with testing -- OUT OF ALL INFECTED TRAVELERS
num_trigger_vec_test_everyone <- rep(0, num_sims)

for (i in 1:num_sims) {
  num_trigger <- 0
  prob_total <- 0
  prob_previouslyfailed <- 1
  
  while (prob_total < threshold){
    index <- floor(runif(1, min = 1, max = num_draws))
    if (!is.na(qd_test[index])){
      this_qd <- qd_test[index]
      
      prob_total <- 1 - (1 - this_qd)*prob_previouslyfailed
      prob_previouslyfailed <- prob_previouslyfailed * (1 - this_qd)
    }
    num_trigger <- num_trigger + 1
  } 
  
  num_trigger_vec_test_everyone[i] <- num_trigger
}

A <- num_trigger_vec_notest
B <- num_trigger_vec_test_everyone

ggplot() + 
  geom_histogram(aes(x = A), alpha = 0.5, bins = max(A, B)) + 
  geom_histogram(aes(x = B), alpha = 0.5, fill = "blue", bins = max(A, B))

# cat("number required to attempt travel to likely trigger an outbreak, no testing: ", round(mean(A), 1), "pm", round(sd(A), 1), 
#     "\nnumber required to attempt travel to likely trigger an outbreak, with testing: ", round(mean(B), 1), "pm", round(sd(B), 1),
#     "\nE[B] - E[A]: ", round(mean(B), 1) - round(mean(A), 1),
#     "\nP(B > A): ", round(prob_A_greater_than_B(B, A), 2),
#     "\nP(B = A): ", round(prob_A_equals_B(B, A), 2))

cat("number required to attempt travel to likely trigger an outbreak\n", 
    round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
    round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
    round(mean(B), 1) - round(mean(A), 1), "people\n", # "E[B] - E[A]"
    round(prob_A_greater_than_B(B, A), 2), "\n", # P(B > A)
    round(prob_A_equals_B(B, A), 2)) # P(B = A)

# _____________________________________________________________________
# COMPUTE time to first secondary case at the destination and number required to attempt travel to generate secondary case ####
# using a fixed arrival rate
# _____________________________________________________________________
lambda <- 1 # rate of infected travelers/day
#lambda <- 1/7 # 1 per week 
#lambda <- 1/14 # 2 per month

# keep this for sensitivity analysis
# prob_func_nonhomogeneousrate = function(t) {lambda*exp(r*t)} # non-homogeneous arrival time
#arrival_times <- nhpp.event.times(rate = lambda, num.events = 30, prob_func_nonhomogeneous)

# negative binomial parameters
size <- k # same as r
prob <- 1/(1+R0/k)

time_to_first_secondary_case_notest <- rep(0, num_sims)
time_to_first_secondary_case_test <- rep(0, num_sims)

N_of_first_secondary_case_notest <- rep(0, num_sims)
N_of_first_secondary_case_test <- rep(0, num_sims)

for (num_iter in 1:num_sims){
  #* NO TESTING ####
  # Generate 30 arrival times
  arrival_times <- hpp.event.times(rate = lambda, num.events = 30)
  
  # Choose 30 people from the num_draws infected travelers already generated
  people_indices <- sample(1:num_draws, 30, replace=FALSE)
  
  # Starting with the first infected traveler, see if they infected anyone. If yes, break. If not, check next traveler.
  for (i in 1:30) {
    this_Rd <- Rds[people_indices[i]]
    this_infection_age <- infection_ages[people_indices[i]]
    
    inf_in_this_generation <- rpois(1, this_Rd)
    
    if (inf_in_this_generation > 0){
      length_of_first_generation <- generation_interval - this_infection_age
      if (length_of_first_generation < 0) {
        length_of_first_generation <- 0
      }
      
      time_to_first_secondary_case_notest[num_iter] <- arrival_times[i] + length_of_first_generation
      N_of_first_secondary_case_notest[num_iter] <- i
      
      break
    }
  }
  
  if (i == 30){
    print("WARNING: may need to increase number of people drawn -- without testing scenario")
  }
  
  #* WITH TESTING ####
  # generate 90 arrival times
  arrival_times <- hpp.event.times(rate = lambda, num.events = 120)
  
  # choose 90 people from the num_draws infected travelers already generated
  people_indices <- sample(1:num_draws, 120, replace=FALSE)
  
  who_tested_neg <- is_test_neg[people_indices] == 1
  
  if (sum(who_tested_neg) < 10){
    print("WARNING: may need to increase number of people drawn -- with testing scenario")
    print(sum(who_tested_neg))
  }
  
  for (i in 1:120) {
    this_Rd <- Rds[people_indices[i]]
    
    if (who_tested_neg[i] == FALSE) {
      this_Rd <- 0 # remove those who were caught by screening
    }
    
    this_infection_age <- infection_ages[people_indices[i]]
    
    inf_in_this_generation <- rpois(1, this_Rd)
    
    if (inf_in_this_generation > 0){
      length_of_first_generation <- generation_interval - this_infection_age
      if (length_of_first_generation < 0) {
        length_of_first_generation <- 0
      }
      
      time_to_first_secondary_case_test[num_iter] <- arrival_times[i] + length_of_first_generation
      N_of_first_secondary_case_test[num_iter] <- i
      
      break
    }
  }
}

A <- N_of_first_secondary_case_notest
B <- N_of_first_secondary_case_test

# ggplot() + 
#   geom_histogram(aes(x = A), alpha = 0.5, bins = max(A, B)) + 
#   geom_histogram(aes(x = B), alpha = 0.5, fill = "blue", bins = max(A, B))

# cat("infected traveler who generated first secondary case, no testing:  ", round(mean(A), 1), "pm", round(sd(A), 1), 
#     "\ninfected traveler who generated first secondary case, with testing: ", round(mean(B), 1), "pm", round(sd(B), 1),
#     "\nE[B] - E[A]: ", round(mean(B), 1) - round(mean(A), 1),
#     "\nP(B > A): ", round(prob_A_greater_than_B(B, A), 2),
#     "\nP(B = A): ", round(prob_A_equals_B(B, A), 2))

cat("infected traveler who generated first secondary case\n", 
    round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
    round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
    round(mean(B), 1) - round(mean(A), 1), "people\n", # "E[B] - E[A]"
    round(prob_A_greater_than_B(B, A), 2), "\n", # P(B > A)
    round(prob_A_equals_B(B, A), 2)) # P(B = A)

A <- time_to_first_secondary_case_notest
B <- time_to_first_secondary_case_test

# ggplot() + 
#   geom_histogram(aes(x = A), alpha = 0.5, bins = ceiling(max(A, B))) + 
#   geom_histogram(aes(x = B), alpha = 0.5, fill = "blue", bins = ceiling(max(A, B))) + 
#   theme_niwot() + 
#   labs(x = "", y = "")

# cat("mean time to first secondary case, no testing:  ", round(mean(A), 1), "pm", round(sd(A), 1), 
#     "\nmean time to first secondary case, with testing: ", round(mean(B), 1), "pm", round(sd(B), 1),
#     "\nE[B] - E[A]: ", round(mean(B), 1) - round(mean(A), 1),
#     "\nP(B > A): ", round(prob_A_greater_than_B(B, A), 1))

cat("mean time to first secondary case: lambda = ", lambda, "\n",
    round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
    round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
    round(mean(B), 1) - round(mean(A), 1), "days\n", # "E[B] - E[A]"
    round(prob_A_greater_than_B(B, A), 2), "\n") # P(B > A)
    

# _____________________________________________________________________
# COMPUTE time to first 10 and 100 cases ####
# _____________________________________________________________________
# negative binomial parameters
size <- k # same as r
prob <- 1/(1+R0/k)

N_vec <- c(10, 100)

#ptm <- proc.time()
for (N in N_vec) {
  time_to_first_N_cases_notest <- c()
  time_to_first_N_cases_test <- c()
  
  for (num_iter in 1:num_sims){
    #* NO TESTING ####
    # generate N+50 arrival times
    # arrival_times <- nhpp.event.times(rate = lambda, num.events = N+50, prob_func)
    arrival_times <- hpp.event.times(rate = lambda, num.events = N+50)
    
    # choose N+50 people from the num_draws infected travelers already generated
    people_indices <- sample(1:num_draws, N+50, replace=FALSE)
    
    this_time <- compute_time_to_N_infections(people_indices, arrival_times)
    
    time_to_first_N_cases_notest <- c(time_to_first_N_cases_notest, this_time)
    
    #* WITH TESTING ####
    # generate 100 arrival times
    # arrival_times <- nhpp.event.times(rate = lambda, num.events = (5*N), prob_func)
    arrival_times <- hpp.event.times(rate = lambda, num.events = 10*N)
    
    # choose 100 people from the num_draws infected travelers already generated
    people_indices <- sample(1:num_draws, 10*N, replace=FALSE)
    
    # Remove those who tested positive
    who_tested_neg <- is_test_neg[people_indices] == 1
    people_indices <- people_indices[who_tested_neg]
    arrival_times <- arrival_times[who_tested_neg]
    
    if (sum(who_tested_neg) < N){
      print("WARNING: may need to increase number of people drawn")
      print(sum(who_tested_neg))
    }
    
    this_time <- compute_time_to_N_infections(people_indices, arrival_times)
    time_to_first_N_cases_test <- c(time_to_first_N_cases_test, this_time)
  }
  
  A <- time_to_first_N_cases_notest
  B <- time_to_first_N_cases_test
  
  # cat("time to first", N, "cases, no testing:  ", round(mean(A), 2), "pm", round(sd(A), 2), 
  #     "\ntime to first", N, "cases, with testing: ", round(mean(B), 2), "pm", round(sd(B), 2),
  #     "\nE[B] - E[A]: ", round(mean(B), 2) - round(mean(A), 2),
  #     "\nP(B > A): ", round(prob_A_greater_than_B(B, A), 2))
  
  cat("mean time to first", N, "cases: lambda =", lambda, "\n",
      round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
      round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
      round(mean(B), 1) - round(mean(A), 1), "days\n", # "E[B] - E[A]"
      round(prob_A_greater_than_B(B, A), 2), "\n") # P(B > A)
}
#proc.time() - ptm

# ggplot() + 
#   geom_histogram(aes(x = A), alpha = 0.5, bins = round(ceiling(max(A, B))/2)) + 
#   geom_histogram(aes(x = B), alpha = 0.5, fill = "blue", bins = round(ceiling(max(A, B))/2)) + 
#   theme_niwot() + 
#   labs(x = "", y = "") + 
#   theme(axis.line.y = element_blank(),
#         axis.text.y = element_blank(),
#         axis.ticks.y = element_blank())
# 
# # Plot B-A
# B_minus_A <- sample(B, 10000, replace = TRUE) - sample(A, 10000, replace = TRUE)
# 
# ggplot() + 
#   geom_histogram(aes(x = B_minus_A), alpha = 0.5) +
#   geom_vline(aes(xintercept = 0)) + 
#   theme_niwot() + 
#   labs(x = "", y = "") + 
#   theme(axis.line.y = element_blank(),
#         axis.text.y = element_blank(),
#         axis.ticks.y = element_blank()) + 
#   xlim(-max(abs(B_minus_A)), max(abs(B_minus_A)))
