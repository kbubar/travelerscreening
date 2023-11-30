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
this_pathogen <- "Ebola"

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
# ggplot() +
#   geom_line(aes(x = df$x, y = df$y, group = df$ID), linewidth = 0.5, color = "darkgray", alpha = 0.1) +
#   geom_line(aes(x = c(mean(t_detect), mean(t_peak), mean(t_clearance)), y = c(LOD_PCR, mean(peak_VL), LOD_PCR)), linewidth = 1, color = "darkmagenta") +
#   geom_hline(aes(yintercept = infectious_threshold), alpha = 0.6, linetype = "dashed") +
#   geom_hline(aes(yintercept = LOD_PCR), alpha = 0.6, linetype = "dashed") +
#   #geom_vline(aes(xintercept = this_t_start_inf)) +
#   #geom_vline(aes(xintercept = this_t_end_inf)) +
#   ylab("Viral genetic material\n(log10 copies/mL)") +
#   xlab("Time since exposure (days)") +
#   scale_y_continuous(expand = c(0, 0), lim = c(0, 12)) +
#   scale_x_continuous(expand = c(0, 0), lim = c(0, 80)) +
#   ggtitle(this_pathogen) +
#   theme_niwot_lined() +
#   theme(legend.position = "none")

# _____________________________________________________________________
# SIMULATE each travelers infection age and compute their Rd ####
# Use the inverse cdf method to draw individual infection ages
# _____________________________________________________________________

vec_infection_age <- c()
vec_Ri <- rep(0, num_draws) # ind. reproductive number Ri
vec_Rd <- rep(0, num_draws) # ind. Rd | infection age at travel
vec_Rd_test  <- rep(0, num_draws)
vec_is_test_neg  <- rep(0, num_draws)
vec_num_in_firstgen <- rep(0, num_draws) # number of people infected by inf. traveler at the destination

# Timing: very fast
# ptm <- proc.time()
# Loop over all simulated travelers
for (ii in 1:(num_draws)) {
  
  # Draw infection age using inverse CDF method
  u <- runif(1, 0, 1)
  this_infection_age <- round(-log(1 - (1-exp(-R0))*u)/(R0/t_duration[ii]), 2) 
  vec_infection_age <- c(vec_infection_age, this_infection_age)
  
  # Compute this individual Ri and Rd | this infection age
  # First load their VL params
  this_t_start_inf <- t_start_inf[ii]
  this_t_detect <- t_detect[ii]
  this_t_peak <- t_peak[ii]
  this_peak_VL <- peak_VL[ii]
  this_t_end_inf <- t_end_inf[ii]
  this_t_duration <- t_duration[ii]
  this_t_clearance <- t_clearance[ii]
  
  this_Ri <- calculate_R_d(0)
  vec_Ri[ii] <- this_Ri
  
  this_Rd <- calculate_R_d(this_infection_age)
  vec_Rd[ii] <- this_Rd
  
  # Store if this individual would be detectable by screening, 0 == test is positive, 1 == test is negative
  vec_is_test_neg[ii] <- calculate_prob_neg(this_infection_age) # Use rbinom(1, 1, calculate_prob_neg(infection_ages[ii])) if failure rate > 0 
  vec_Rd_test[ii] <- vec_is_test_neg[ii]*this_Rd # if test is positive, set Rd_test to 0 (Rd after testing)
  
  # Store # of people this individual would infect at the destination
  vec_num_in_firstgen[ii] <- rpois(1, this_Rd)
}
# proc.time() - ptm

#cat("% of travelers caught:", ((num_draws - sum(is_test_neg))/num_draws)*100) 
# cat(((num_draws - sum(vec_is_test_neg))/num_draws)*100, "\n") 
# 
# ggplot() +
#   geom_histogram(aes(vec_Rd), boundary = 0, bins = 40, alpha = 1, fill = "grey80",  col = "grey60") +
#   geom_histogram(aes(x = vec_Rd[!vec_is_test_neg], y = after_stat(count)), boundary = 0, bins = 40, fill = "#DE6E4B", col = "grey60") + # 
#   xlab("Individual R_d") +
#   scale_x_continuous(expand = c(0, 0), lim = c(0, NA)) +
#   scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +
#   theme_niwot_lined() 
#geom_vline(aes(xintercept = mean(Rds))) + 
#geom_vline(aes(xintercept = mean(Rds[!is_test_neg])))

# _____________________________________________________________________
# COMPARE individual R0 with AUC method to Neg Binom ####
# _____________________________________________________________________

neg_binom_R0 <- rnbinom(num_draws, size = k, prob = 1/(1+R0/k))
# vec_Ri is the vector of individual R0 using AUC method

ggplot() +
  geom_histogram(aes(x = vec_Ri), boundary = 0, alpha = 0.5) +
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
# plot_VL <- ggplot() +
#   geom_line(aes(x = df$x[1:100], y = df$y[1:100], group = df$ID[1:100]), size = 0.7, color = "darkgray", alpha = 0.2) +
#   geom_hline(aes(yintercept = infectious_threshold), alpha = 0.6, linetype = "dashed") + 
#   geom_hline(aes(yintercept = LOD_PCR), alpha = 0.6, linetype = "dashed") + 
#   #geom_vline(aes(xintercept = this_t_start_inf)) + 
#   #geom_vline(aes(xintercept = this_t_end_inf)) + 
#   ylab("Viral genetic material\n(log10 copies/mL)") + 
#   xlab("Time since exposure (days)") + 
#   scale_y_continuous(expand = c(0, 0), lim = c(0, 12)) + 
#   scale_x_continuous(expand = c(0, 0), lim = c(0, 45)) + 
#   ggtitle(this_pathogen) + 
#   theme_niwot_lined() + 
#   theme(legend.position = "none")
# 
# plot_hist <- ggplot() +
#   geom_histogram(aes(vec_Rd), boundary = 0, bins = 20, alpha = 1, fill = "grey80",  col = "grey60") +
#   geom_histogram(aes(x = vec_Rd[as.logical(vec_is_test_neg)], y = after_stat(count)), boundary = 0, bins = 20, alpha = 1, fill = "darkmagenta", col = "grey60") + #
#   xlab("Travelers' transmission potential\nat the destination, (   )") +
#   ggtitle(paste0(((num_draws - sum(vec_is_test_neg))/num_draws)*100, "% of travelers caught")) +
#   scale_x_continuous(expand = c(0, 0), lim = c(0, 20)) +
#   scale_y_continuous(expand = c(0, 0), lim = c(0, NA)) +#, labels = c("0", "", "200", "", "400", "")) +
#   theme_niwot_lined() 
# 
# # make width the same for infection age dist and Rd over infection age
# g1 <- ggplotGrob(plot_VL)
# g2 <- ggplotGrob(plot_hist)
# maxWidth = grid::unit.pmax(g1$widths[2:5], g2$widths[2:5])
# g1$widths[2:5] <- as.list(maxWidth)
# g2$widths[2:5] <- as.list(maxWidth)
# 
# maxHeight = grid::unit.pmax(g1$heights[2:10], g2$heights[2:10])
# g1$heights[2:10] <- as.list(maxHeight)
# g2$heights[2:10] <- as.list(maxHeight)
# 
# # export PDF 6.5 inch wide, 2.5 inch tall
# grid.arrange(g1, g2, nrow = 1, widths = unit(c(90, 90), c("mm", "mm")), heights = unit(c(70), c("mm")))

# _____________________________________________________________________
# CALCULATE extinction probability ####
# to calculate, only need R0 and k
# _____________________________________________________________________
f <- function(s0) {s0 - (1 + (R0/k)*(1-s0))^(-k)}
s0 <- uniroot(f, lower = 0.01, upper = 0.99)$root

# sd is the long term extinction probability where the initial infection has Rd and everyone else has R0
vec_sd_notest <- exp(-vec_Rd*(1-s0))
vec_sd_test <- exp(-vec_Rd_test*(1-s0))

# qd is the probability an infected traveler causes an outbreak
vec_qd_notest <- 1 - vec_sd_notest
vec_qd_test <- 1 - vec_sd_test

# _____________________________________________________________________
# COMPUTE number of infected travelers required to trigger an outbreak ####
# _____________________________________________________________________
num_sims <- 20000
threshold <- 0.9
vec_num_trigger_notest <- rep(0, num_sims)
vec_num_trigger_test <- rep(0, num_sims)

for (ii in 1:num_sims) {
  num_trigger_notest <- 0
  num_trigger_test <- 0
  prob_total <- 0
  prob_previouslyfailed <- 1
  vec_traveler_indices <- c(0)
  
  # Simulate number to trigger an outbreak with testing
  while (prob_total < threshold){
    index <- floor(runif(1, min = 1, max = num_draws)) # randomly sample a person
    
    this_qd <- vec_qd_test[index]
    
    prob_total <- 1 - (1 - this_qd)*prob_previouslyfailed
    prob_previouslyfailed <- prob_previouslyfailed * (1 - this_qd)
    
    num_trigger_test <- num_trigger_test + 1
    vec_traveler_indices[num_trigger_test] <- index
  } 
  
  vec_num_trigger_test[ii] <- num_trigger_test
  
  # Simulate number to trigger an outbreak without testing
  # comparing the exact same simulation with testing
  prob_total <- 0
  prob_previouslyfailed <- 1
  
  for (jj in 1:num_trigger_test){
    index <- vec_traveler_indices[jj]
    this_qd <- vec_qd_notest[index]
    
    prob_total <- 1 - (1 - this_qd)*prob_previouslyfailed
    prob_previouslyfailed <- prob_previouslyfailed * (1 - this_qd)
    
    num_trigger_notest <- num_trigger_notest + 1
    
    if (threshold < prob_total){
      break
    }
    
    if (jj == num_trigger_test){
      print("ERROR: mistake in counterfactual scenario without testing")
    }
  }
  
  vec_num_trigger_notest[ii] <- num_trigger_notest
}

A <- vec_num_trigger_notest
B <- vec_num_trigger_test
  
# cat("number required to attempt travel to likely trigger an outbreak\n", 
#     round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
#     round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
#     round(mean(B), 1) - round(mean(A), 1), "people\n", # "E[B] - E[A]"
#     round(sd(B-A), 1), "\n", # sd(B-A)
#     round(prob_A_greater_than_B(B, A), 2), "\n", # P(B > A)
#     round(prob_A_equals_B(B, A), 2)) # P(B = A)

results_df <- data.frame("num_to_trigger_outbreak" = c(round(mean(A), 1), round(sd(A), 1), 
                                                       round(mean(B), 1), round(sd(B), 1),
                                                       round(mean(B-A), 1), round(sd(B-A), 1),
                                                       round(prob_A_greater_than_B(B, A), 2),
                                                       round(prob_A_equals_B(B, A), 2),
                                                       round(sum(B-A >= 7)/num_sims*100, 2)),
                         row.names = c("mean_A", "sd_A", "mean_B", "sd_B", "mean B-A", "sd B-A", "P(B>A)", "P(A==B)", "P((B-A) <= 7)"))

N_to_trigger_notest <- A
N_to_trigger_test <- B

# _____________________________________________________________________
# COMPUTE time to first secondary case at the destination and number required to attempt travel to generate secondary case ####
# using a fixed arrival rate
# _____________________________________________________________________
lambda_vec <- c(1, 1/7, 1/14) # rate of infected travelers/day
#lambda <- 1/7 # 1 per week 
#lambda <- 1/14 # 2 per month

for (lambda in lambda_vec) {
  # keep this for sensitivity analysis
  # prob_func_nonhomogeneousrate = function(t) {lambda*exp(r*t)} # non-homogeneous arrival time
  # arrival_times <- nhpp.event.times(rate = lambda, num.events = 30, prob_func_nonhomogeneous)
  
  # negative binomial parameters
  size <- k # same as r
  prob <- 1/(1+R0/k)
  
  time_to_first_secondary_case_notest <- rep(0, num_sims)
  time_to_first_secondary_case_test <- rep(0, num_sims)
  num_to_secondary_case_notest <- rep(0, num_sims)
  num_to_secondary_case_test <- rep(0, num_sims)
  
  for (ii in 1:num_sims) {
    num_notest <- 0
    num_test <- 0
    num_travelers <- 1
    
    while (num_test == 0){
      index <- floor(runif(1, min = 1, max = num_draws))
      
      did_they_infect <- vec_num_in_firstgen[index] > 0
      did_they_screen_neg <- vec_is_test_neg[index]
      
      if (did_they_infect == TRUE){
        if (num_notest == 0){
          num_notest <- num_travelers
          
          length_of_first_gen_notest <- generation_interval - vec_infection_age[index]
          if (length_of_first_gen_notest < 0){
            length_of_first_gen_notest <- 0
          }
        }
        
        if (did_they_screen_neg == TRUE){
          num_test <- num_travelers
          
          length_of_first_gen_test <- generation_interval - vec_infection_age[index]
          if (length_of_first_gen_test < 0){
            length_of_first_gen_test <- 0
          }
        }
      }
      
      num_travelers <- num_travelers + 1
    }
    
    num_to_secondary_case_notest[ii] <- num_notest
    num_to_secondary_case_test[ii] <- num_test
    
    arrival_times <- hpp.event.times(rate = lambda, num.events = num_test)
    
    time_to_first_secondary_case_test[ii] <- arrival_times[num_test] + length_of_first_gen_test
    time_to_first_secondary_case_notest[ii] <- arrival_times[num_notest] + length_of_first_gen_notest
    
  }
  
  A <- num_to_secondary_case_notest
  B <- num_to_secondary_case_test
  
  # cat("infected traveler who generated first secondary case\n", 
  #     round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
  #     round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
  #     round(mean(B), 1) - round(mean(A), 1), "people\n", # "E[B] - E[A]"
  #     round(sd(B-A), 1), "\n", # sd(B-A)
  #     round(prob_A_greater_than_B(B, A), 2), "\n", # P(B > A)
  #     round(prob_A_equals_B(B, A), 2)) # P(B = A)
  
  if (lambda == 1){
    results_df["num_to_gen_secondary"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                            round(mean(B), 1), round(sd(B), 1),
                                            round(mean(B-A), 1), round(sd(B-A), 1),
                                            round(prob_A_greater_than_B(B, A), 2),
                                            round(prob_A_equals_B(B, A), 2),
                                            round(sum(B-A >= 7)/num_sims*100, 2))
    N_to_1_notest <- A
    N_to_1_test <- B
  }
  
  A <- time_to_first_secondary_case_notest
  B <- time_to_first_secondary_case_test
  
  # cat("mean time to first secondary case: lambda = ", lambda, "\n",
  #     round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
  #     round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
  #     round(mean(B), 1) - round(mean(A), 1), "days\n", # "E[B] - E[A]"
  #     round(sd(B-A), 1), "\n", # sd(B-A)
  #     round(prob_A_greater_than_B(B, A), 2), "\n") # P(B > A)
  
  if (lambda == 1){
    results_df["time_to_1_case_lambda1"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                              round(mean(B), 1), round(sd(B), 1),
                                              round(mean(B-A), 1), round(sd(B-A), 1),
                                              round(prob_A_greater_than_B(B, A), 2),
                                              round(prob_A_equals_B(B, A), 2),
                                              round(sum(B-A >= 7)/num_sims*100, 2))
    
    time_to_1_lambda1_notest <- A
    time_to_1_lambda1_test <- B
    
  } else if (lambda == 1/7) {
    results_df["time_to_1_case_lambda1/7"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                round(mean(B), 1), round(sd(B), 1),
                                                round(mean(B-A), 1), round(sd(B-A), 1),
                                                round(prob_A_greater_than_B(B, A), 2),
                                                round(prob_A_equals_B(B, A), 2),
                                                round(sum(B-A >= 7)/num_sims*100, 2))
    
    time_to_1_lambda17_notest <- A
    time_to_1_lambda17_test <- B
    
  } else if (lambda == 1/14) {
    results_df["time_to_1_case_lambda1/14"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                 round(mean(B), 1), round(sd(B), 1),
                                                 round(mean(B-A), 1), round(sd(B-A), 1),
                                                 round(prob_A_greater_than_B(B, A), 2),
                                                 round(prob_A_equals_B(B, A), 2),
                                                 round(sum(B-A >= 7)/num_sims*100, 2))
    time_to_1_lambda114_notest <- A
    time_to_1_lambda114_test <- B
    
  } else {
    print("ERROR storing time to 1 case")
  }
  
  # _____________________________________________________________________
  # COMPUTE time to first 10 and 100 cases ####
  # _____________________________________________________________________
  
  N_vec <- c(10, 100)
  
  #ptm <- proc.time()
  for (N in N_vec) {
    time_to_first_N_cases_notest <- rep(0, num_sims)
    time_to_first_N_cases_test <- rep(0, num_sims)
    
    for (ii in 1:num_sims) {
      # generate 10*N arrival times and corresponding individuals indices
      # arrival_times <- nhpp.event.times(rate = lambda, num.events = N+50, prob_func) # save for sensitivity analysis
      arrival_times_total <- hpp.event.times(rate = lambda, num.events = 10*N)
      people_indices_total <- sample(1:num_draws, 10*N, replace = TRUE)
      
      who_tested_neg <- vec_is_test_neg[people_indices_total] == 1
      people_indices_testneg <- people_indices_total[who_tested_neg]
      arrival_times_testneg <- arrival_times_total[who_tested_neg]
      
      people_indices_testpos <- people_indices_total[!who_tested_neg]
      arrival_times_testpos <- arrival_times_total[!who_tested_neg]
      
      if (sum(who_tested_neg) < N){
        print("WARNING: may need to increase number of people drawn")
        print(sum(who_tested_neg))
      }
      
      times_vec_test <- compute_time_to_N_infections_test(people_indices_testneg, arrival_times_testneg)
      time_to_N_test <- times_vec_test[N]
      
      # Check to make sure someone was caught by testing -- if not time to N cases is the same with and without testing
      if (length(people_indices_testpos) > 0) {
        time_to_N_notest <- compute_time_to_N_infections_notest(people_indices_testpos, arrival_times_testpos, times_vec_test)
      } else {
        time_to_N_notest <- time_to_N_test 
      }
      
      time_to_first_N_cases_notest[ii] <- time_to_N_notest
      time_to_first_N_cases_test[ii] <- time_to_N_test
    }
    
    A <- time_to_first_N_cases_notest
    B <- time_to_first_N_cases_test
    
    # cat("mean time to first", N, "cases: lambda =", lambda, "\n",
    #     round(mean(A), 1), "(", round(sd(A), 1), ")\n", # no testing
    #     round(mean(B), 1), "(", round(sd(B), 1), ")\n", # with testing
    #     round(mean(B), 1) - round(mean(A), 1), "days\n", # "E[B] - E[A]"
    #     round(sd(B-A), 1), "\n", # sd(B-A)
    #     round(prob_A_greater_than_B(B, A), 2), "\n") # P(B > A)
    
    if (N == 10 && lambda == 1){
      results_df["time_to_10_cases_lambda1"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                  round(mean(B), 1), round(sd(B), 1),
                                                  round(mean(B-A), 1), round(sd(B-A), 1),
                                                  round(prob_A_greater_than_B(B, A), 2),
                                                  round(prob_A_equals_B(B, A), 2),
                                                  round(sum(B-A >= 7)/num_sims*100, 2))
      time_to_10_lambda1_notest <- A
      time_to_10_lambda1_test <- B
      
    } else if (N == 100 && lambda == 1) {
      results_df["time_to_100_cases_lambda1"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                   round(mean(B), 1), round(sd(B), 1),
                                                   round(mean(B-A), 1), round(sd(B-A), 1),
                                                   round(prob_A_greater_than_B(B, A), 2),
                                                   round(prob_A_equals_B(B, A), 2),
                                                   round(sum(B-A >= 7)/num_sims*100, 2))
      
      time_to_100_lambda1_notest <- A
      time_to_100_lambda1_test <- B
      
    } else if (N == 10 && lambda == 1/7) {
      results_df["time_to_10_cases_lambda1/7"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                    round(mean(B), 1), round(sd(B), 1),
                                                    round(mean(B-A), 1), round(sd(B-A), 1),
                                                    round(prob_A_greater_than_B(B, A), 2),
                                                    round(prob_A_equals_B(B, A), 2),
                                                    round(sum(B-A >= 7)/num_sims*100, 2))
      
      time_to_10_lambda17_notest <- A
      time_to_10_lambda17_test <- B
      
    } else if (N == 100 && lambda == 1/7) {
      results_df["time_to_100_cases_lambda1/7"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                     round(mean(B), 1), round(sd(B), 1),
                                                     round(mean(B-A), 1), round(sd(B-A), 1),
                                                     round(prob_A_greater_than_B(B, A), 2),
                                                     round(prob_A_equals_B(B, A), 2),
                                                     round(sum(B-A >= 7)/num_sims*100, 2))
      
      time_to_100_lambda17_notest <- A
      time_to_100_lambda17_test <- B
      
    } else if (N == 10 && lambda == 1/14) {
      results_df["time_to_10_cases_lambda1/14"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                     round(mean(B), 1), round(sd(B), 1),
                                                     round(mean(B-A), 1), round(sd(B-A), 1),
                                                     round(prob_A_greater_than_B(B, A), 2),
                                                     round(prob_A_equals_B(B, A), 2),
                                                     round(sum(B-A >= 7)/num_sims*100, 2))
      
      time_to_10_lambda114_notest <- A
      time_to_10_lambda114_test <- B
      
    } else if (N == 100 && lambda == 1/14) {
      results_df["time_to_100_cases_lambda1/14"] <- c(round(mean(A), 1), round(sd(A), 1), 
                                                      round(mean(B), 1), round(sd(B), 1),
                                                      round(mean(B-A), 1), round(sd(B-A), 1),
                                                      round(prob_A_greater_than_B(B, A), 2),
                                                      round(prob_A_equals_B(B, A), 2),
                                                      round(sum(B-A >= 7)/num_sims*100, 2))
      
      time_to_100_lambda114_notest <- A
      time_to_100_lambda114_test <- B
      
    } else {
      print("ERROR adding columns to dataframe")
    }
  }
}

proc.time() - ptm

write.csv(results_df, paste0("results_", this_pathogen, ".csv"), row.names = TRUE)


# # export PDF 
# PLOTTING
# xlim_num_to_trigger <- 30
# xlim_num_to_secondary <- 15
# xlim_lambda1_AB <- 40
# xlim_lambda1_diff <- 30
# xlim_lambda17_AB <- 100
# xlim_lambda17_diff <- 50
# xlim_lambda114_AB <- 200
# xlim_lambda114_diff <- 50
# 
# # PLOTS - N travelers required to...
# num_bins <- xlim_num_to_trigger
# plot_num_to_trigger_AB <- plot_histogram_AB(N_to_trigger_notest, N_to_trigger_test, xlim_num_to_trigger+1)  
# plot_num_to_trigger_AB
# plot_num_to_trigger_diff <- plot_histogram_ABdiff(N_to_trigger_notest, N_to_trigger_test, xlim_num_to_trigger)  
# 
# num_bins <- xlim_num_to_secondary
# plot_num_to_secondary_AB <- plot_histogram_AB(N_to_1_notest, N_to_1_test, xlim_num_to_secondary) 
# plot_num_to_secondary_diff <- plot_histogram_ABdiff(N_to_1_notest, N_to_1_test, xlim_num_to_secondary)  
#   
# # PLOTS - time to X number of cases
# # lambda = 1, AB
# 
# num_bins <- xlim_lambda1_AB
# plot_time_to_1_lambda1_AB <- plot_histogram_AB(time_to_1_lambda1_notest, time_to_1_lambda1_test, xlim_lambda1_AB)  
# plot_time_to_10_lambda1_AB <- plot_histogram_AB(time_to_10_lambda1_notest, time_to_10_lambda1_test, xlim_lambda1_AB)  
# plot_time_to_100_lambda1_AB <- plot_histogram_AB(time_to_100_lambda1_notest, time_to_100_lambda1_test, xlim_lambda1_AB)  
# 
# # lambda = 1, diff
# num_bins <- xlim_lambda1_diff
# plot_time_to_1_lambda1_diff <- plot_histogram_ABdiff(time_to_1_lambda1_notest, time_to_1_lambda1_test, xlim_lambda1_diff)  
# plot_time_to_10_lambda1_diff <- plot_histogram_ABdiff(time_to_10_lambda1_notest, time_to_10_lambda1_test, xlim_lambda1_diff) 
# plot_time_to_100_lambda1_diff <- plot_histogram_ABdiff(time_to_100_lambda1_notest, time_to_100_lambda1_test, xlim_lambda1_diff) 
# 
# # lambda = 1/7, AB
# num_bins <- xlim_lambda17_AB
# plot_time_to_1_lambda17_AB <- plot_histogram_AB(time_to_1_lambda17_notest, time_to_1_lambda17_test, xlim_lambda17_AB)  
# plot_time_to_10_lambda17_AB <- plot_histogram_AB(time_to_10_lambda17_notest, time_to_10_lambda17_test, xlim_lambda17_AB)  
# plot_time_to_100_lambda17_AB <- plot_histogram_AB(time_to_100_lambda17_notest, time_to_100_lambda17_test, xlim_lambda17_AB)  
# 
# # lambda = 1/7, diff
# num_bins <- xlim_lambda17_diff
# plot_time_to_1_lambda17_diff <- plot_histogram_ABdiff(time_to_1_lambda17_notest, time_to_1_lambda17_test, xlim_lambda17_diff)  
# plot_time_to_10_lambda17_diff <- plot_histogram_ABdiff(time_to_10_lambda17_notest, time_to_10_lambda17_test, xlim_lambda17_diff) 
# plot_time_to_100_lambda17_diff <- plot_histogram_ABdiff(time_to_100_lambda17_notest, time_to_100_lambda17_test, xlim_lambda17_diff) 
# 
# # lambda = 1/14, AB
# num_bins <- xlim_lambda114_AB
# plot_time_to_1_lambda114_AB <- plot_histogram_AB(time_to_1_lambda114_notest, time_to_1_lambda114_test, xlim_lambda114_AB)  
# plot_time_to_10_lambda114_AB <- plot_histogram_AB(time_to_10_lambda114_notest, time_to_10_lambda114_test, xlim_lambda114_AB)  
# plot_time_to_100_lambda114_AB <- plot_histogram_AB(time_to_100_lambda114_notest, time_to_100_lambda114_test, xlim_lambda114_AB)  
# 
# # lambda = 1/14, diff
# num_bins <- xlim_lambda114_diff
# plot_time_to_1_lambda114_diff <- plot_histogram_ABdiff(time_to_1_lambda114_notest, time_to_1_lambda114_test, xlim_lambda114_diff)  
# plot_time_to_10_lambda114_diff <- plot_histogram_ABdiff(time_to_10_lambda114_notest, time_to_10_lambda114_test, xlim_lambda114_diff) 
# plot_time_to_100_lambda114_diff <- plot_histogram_ABdiff(time_to_100_lambda114_notest, time_to_100_lambda114_test, xlim_lambda114_diff) 
# 
# grid.arrange(plot_num_to_trigger_AB, plot_num_to_trigger_diff,
#              plot_num_to_secondary_AB, plot_num_to_secondary_diff,
#              nrow = 2, ncol = 2, widths = unit(c(90, 90), c("mm", "mm")))#, heights = unit(c(70), c("mm")))
# 
# grid.arrange(plot_time_to_1_lambda1_AB, plot_time_to_1_lambda1_diff,
#              plot_time_to_10_lambda1_AB, plot_time_to_10_lambda1_diff,
#              plot_time_to_100_lambda1_AB, plot_time_to_100_lambda1_diff,
#              
#              plot_time_to_1_lambda17_AB, plot_time_to_1_lambda17_diff,
#              plot_time_to_10_lambda17_AB, plot_time_to_10_lambda17_diff,
#              plot_time_to_100_lambda17_AB, plot_time_to_100_lambda17_diff,
#              
#              plot_time_to_1_lambda114_AB, plot_time_to_1_lambda114_diff,
#              plot_time_to_10_lambda114_AB, plot_time_to_10_lambda114_diff,
#              plot_time_to_100_lambda114_AB, plot_time_to_100_lambda114_diff,
#              nrow = 9, ncol = 2, widths = unit(c(90, 90), c("mm", "mm")))#, heights = unit(c(70), c("mm")))

