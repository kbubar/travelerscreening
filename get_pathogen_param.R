
if (this_pathogen == "SARS-CoV-1") {
  # SCALAR PARAMETERS
  R0 <- 2.55
  k <- 0.21
  r <- 0.041
  LOD_PCR <- 2.6 # log10 copies/mL
  generation_interval <- 8.4
  infectious_threshold <- 6.5 # change for sensitivity analysis {5.5, 7.5}
  
  # VECTOR PARAMETERS
  # Stochastically draw num_draws viral load trajectories
  # Independent sampling:
  t_symptom <- runif(num_draws, 2, 10)
  # t_symptom <- rlnorm(num_draws, meanlog = 1.211626, sdlog = 0.8196781) # values match mean = 4.7, sd = 4.6, calculated in "SARS_1_lognormal_incubation_period.R", units: days since exposure
  t_detect_from_so <- runif(num_draws, 0, 9) # units: days since symptom onset # rep(6, num_draws) 
  t_detect <- t_symptom + t_detect_from_so # units: days since exposure
  peak_VL <- runif(num_draws, 5.8, 8.5)
  
  # Dependent sampling:
  # make sure t_detect < t_peak
  t_peak <- rep(0, num_draws)
  for (ii in 1:num_draws){
    while (t_detect[ii] > t_peak[ii]){
      t_peak_from_so <- runif(1, 7, 14)
      t_peak[ii] <- t_symptom[ii] + t_peak_from_so
    }
  }
  
  t_clearance_from_so <- runif(num_draws, 18, 28)
  t_clearance <- t_symptom + t_clearance_from_so # days since exposure
  
  # t_duration is equivalent to time of hospitalization for SARS-CoV-1, 
  # assuming all the cases we're interested in are hospitalized (see manuscript for details)
  t_duration <- rep(0, num_draws)
  t_hosp_from_so <- rtruncnorm(num_draws, a = -1, b = 9, mean = 2.9, sd = 2.6)
  t_duration <- t_symptom + t_hosp_from_so
  
} else if (this_pathogen == "SARS-CoV-2") {
  # SCALAR PARAMETERS
  R0 <- 2.8
  k <- 0.55
  r <- 0.2
  LOD_PCR_CT <- 40 # CT
  LOD_PCR <- (LOD_PCR_CT - 40.93733)/-3.60971 + log(250, base = 10)
  infectious_threshold <- 5
  generation_interval <- 5.9
  
  # VECTOR PARAMETERS
  # (stochastically draw num_draws viral load trajectories)
  t_detect <- runif(num_draws, 2.6, 3.8) # units: days since exposure
  t_peak_from_detect <- rgamma(num_draws, shape = 2.3, rate = 0.7)
  t_peak <- t_detect + t_peak_from_detect
  peak_CT <- rnorm(num_draws, mean = 22.3, sd = 4.2) # CT
  peak_VL <- (peak_CT - 40.93733)/-3.60971 + log(250, base = 10) # conversion from CT to VL (from Casey, originally Stephen)
  t_clearance_from_peak <- rgamma(num_draws, shape = 2.4, rate = 0.3)
  t_clearance <- t_clearance_from_peak + t_peak
  
  # t_duration is equivalent to time of clearance for SARS-CoV-2, not including hosp. here 
  t_duration <- t_clearance
  
  
} else if (this_pathogen == "Ebola") {
  # SCALAR PARAMETERS
  R0 <- 1.8
  k <- 0.18
  r <- 0.11
  LOD_PCR <- 2.7 # log10 copies/mL
  generation_interval <- 13
  infectious_threshold <- 7 # change for sensitivity analysis {6, 8}
  
  # VECTOR PARAMETERS:
  # Stochastically draw num_draws viral load trajectories
  # Independent sampling:
  t_symptom <- runif(num_draws, 5, 13) # units: days since exposure, onset of DRY symptoms
  t_detect_from_so <- runif(num_draws, 0, 3) # units: days since symptom onset
  t_detect <- t_symptom + t_detect_from_so # units: days since exposure
  t_hosp_from_so <- rtruncnorm(num_draws, a = 2, b = 7, mean = 4.5, sd = 2.5)
  t_hosp <- t_symptom + t_hosp_from_so
  peak_VL <- runif(num_draws, 6.5, 9.2)
  t_peak_VL_from_so <- runif(num_draws, 3, 6)
  t_peak <- t_symptom + t_peak_VL_from_so
  t_clearance_from_so <- rtruncnorm(num_draws, a = 9, b = 16.5, mean = 12.7, sd = 3.8)
  t_clearance <- t_symptom + t_clearance_from_so
  
  # t_duration is equivalent to time of hospitalization for Ebola, assuming all the cases we're interested in are hospitalized (see manuscript for details)
  t_duration <- t_hosp  
  
  
} else if (this_pathogen == "influenza") {
  # SCALAR PARAMETERS
  R0 <- 1.26 # Goyal2021
  k <- 2.36 # Goyal2021
  r <- 0.2 # FIXME: IS THIS EVER USED?
  
  # Params from Casey
  LOD_PCR <- 2.95
  infectious_threshold <- 4
  generation_interval <- 2.6
  
  # VECTOR PARAMETERS
  # (stochastically draw num_draws viral load trajectories)
  t_detect <- runif(num_draws, 0.5, 1.5) # units: days since exposure
  t_peak_from_detect <- runif(num_draws, 1, 3)
  t_peak <- t_detect + t_peak_from_detect
  peak_VL <- runif(num_draws, 6, 8.5)
  t_clearance_from_peak <- runif(num_draws, 2, 3)
  t_clearance <- t_clearance_from_peak + t_peak
  
  # t_duration is equivalent to time of clearance for SARS-CoV-2, not including hosp. here 
  t_duration <- t_clearance
  
} else {
  print("ERROR: typo or unknown name for this_pathogen")
}

# INFECTIOUS THRESHOLD -- CALCULATE BEGIN AND END OF INF. PERIOD
max_t <- max(t_clearance)
time_vec <- seq(0, max_t, by = 0.5)

t_start_inf <- rep(NA, num_draws)
t_end_inf <- rep(NA, num_draws)
AUC <- rep(NA, num_draws)

# calculate t_start_inf and t_end_inf from VL
# and AUC under infectiousness curve
for (ii in 1:num_draws) {
  this_t_detect <- t_detect[ii]
  this_t_peak <- t_peak[ii]
  this_peak_VL <- peak_VL[ii]
  this_t_clearance <- t_clearance[ii]
  
  temp <- calculate_t_start_and_end_inf(time_vec)
  t_start_inf[ii] <- temp[1]
  t_end_inf[ii] <- temp[2]
  
  this_t_start_inf <- t_start_inf[ii]
  this_t_end_inf <- t_end_inf[ii]
  
  AUC[ii] <- AUC_to_calculate_R0()
}

# If VL never crosses infectious threshold, make AUC = 0
AUC[is.na(AUC)] <- 0

#########################################
# Calculate normalizing constant:
# (1) Compute everyone's AUC -- already done above
# (2) take the average, AUC_bar
# (3) constant = R0/AUC_bar

# CORRECT WAY TO CALC. NORMALIZING CONSTANT
AUC_bar <- mean(AUC)
normalizing_constant_I0 <- R0/AUC_bar

# OLD INCORRECT WAY OF CALC. NORMALIZING CONSTANT
# this_t_detect <- mean(t_detect)
# this_t_start_inf <- 6.5 # mean of uniform(5, 8)
# this_peak_VL <- 7.15 # mean of uniform(5.8, 8.5)
# this_t_peak <- 16 # mean of uniform(12, 20)
# this_t_end_inf <- 25.5 # mean of uniform(20, 31)
# this_t_clearance <- 29.5 # mean of uniform(23, 36)
# 
# temp <- calculate_t_start_and_end_inf(seq(0, this_t_clearance, by = 0.1))
# this_t_start_inf <- temp[1]
# this_t_end_inf <- temp[2]
# 
# ### FIXME
# this_I0 <- composite_trapezoid(get_infectiousness, 0, this_t_end_inf)
# normalizing_constant_I0 <- R0/this_I0


# SAVE FOR LATER: other model besides inf. threshold
# t_start_inf <- t_symptom 
# make sure end of viral shedding > peak VL
# t_end_inf <- rep(0, num_draws)
# for (ii in 1:num_draws){
# Save for later: other model besides inf. threshold
# while (t_end_inf[ii] < t_peak[ii]){ 
#   t_end_inf_from_so <- runif(1, 15, 23)
#   t_end_inf[ii] <- t_symptom[ii] + t_end_inf_from_so
# }
# }  
