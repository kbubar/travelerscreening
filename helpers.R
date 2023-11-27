# _____________________________________________________________________
#  ---- Functions for formatting figures
# _____________________________________________________________________
nolabels_theme <- theme(axis.title.x =element_blank(),
                        axis.text.x = element_blank(),
                        axis.title.y = element_blank(),
                        axis.text.y = element_blank(),
                        #plot.title = element_text(size = 12, face = "plain"),
                        legend.position = "none")
onlyx_theme <- theme(axis.title.y = element_blank(),
                     axis.text.y = element_blank(),
                     #plot.title = element_text(size = 12, face = "plain"),
                     legend.position = "none")
onlyy_theme <- theme(axis.title.x = element_blank(),
                     axis.text.x = element_blank(),
                     #plot.title = element_text(size = 12, face = "plain"),
                     legend.position = "none")
alllabels_theme <- theme(#plot.title = element_text(size = 12, face = "plain"),
  legend.position = "none")

theme_niwot <- function(){
  theme_bw() +
    theme(#text = element_text(family = "Helvetica Light"),
      axis.text = element_text(size = 14), 
      axis.title = element_text(size = 16),
      axis.line.x = element_line(color="black"), 
      axis.line.y = element_line(color="black"),
      panel.border = element_blank(),
      panel.grid.major.x = element_blank(),                                          
      panel.grid.minor.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      panel.grid.major.y = element_blank(),  
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), units = , "cm"),
      plot.title = element_text(size = 16, vjust = 1, hjust = 0),
      legend.text = element_text(size = 12),          
      legend.title = element_blank(),                              
      legend.position = c(0.95, 0.15), 
      legend.key = element_blank(),
      legend.background = element_rect(color = "black", 
                                       fill = "transparent", 
                                       linewidth = 2, linetype = "blank"))
}

theme_niwot_lined <- function(){
  theme_bw() +
    theme(#text = element_text(family = "Helvetica Light"),
      axis.text = element_text(size = 14), 
      axis.title = element_text(size = 16),
      axis.line.x = element_line(color="black"), 
      axis.line.y = element_line(color="black"),
      panel.border = element_blank(),
      plot.margin = unit(c(1, 1, 1, 1), units = , "cm"),
      plot.title = element_text(size = 16, vjust = 1, hjust = 0),
      legend.text = element_text(size = 12),          
      legend.title = element_blank(),                              
      legend.position = c(0.95, 0.15), 
      legend.key = element_blank(),
      legend.background = element_rect(color = "black", 
                                       fill = "transparent", 
                                       linewidth = 2, linetype = "blank"))
}

# _____________________________________________________________________
#  ---- Functions for methods
# _____________________________________________________________________

composite_trapezoid <- function(f, a, b) {
  # INPUT:
  #  f: parameter of one variable
  #  a, b: region of integration
  # OUTPUT:
  #  approx: approximate integral of f from a to b, computed using the composite trap. rule
  
  if (is.function(f) == FALSE) {
    stop('f must be a function with one parameter (variable)')
  }
  
  h <- 1e-02 # width of each sub-interval
  n <- ceiling((b - a) / h) # number of sub-intervals
  
  if (a == b){
    return(0)
  }
  
  j <- 1:(n - 1)
  x_j <- a + j * h
  approx <- (h / 2) * (f(a) + 2 * sum(f(x_j)) + f(b))
  
  return(approx)
}

prob_A_greater_than_B <- function(A, B){
  # A and B vectors
  
  sampleA <- sample(A, 10000, replace = TRUE)
  sampleB <- sample(B, 10000, replace = TRUE)
  
  prob <- sum(sampleA > sampleB)/10000
  
}

prob_A_equals_B <- function(A, B){
  # A and B vectors
  
  sampleA <- sample(A, 10000, replace = TRUE)
  sampleB <- sample(B, 10000, replace = TRUE)
  
  prob <- sum(sampleA == sampleB)/10000
  
}

AUC_to_calculate_R0 <- function(){
  # INPUT:
  #  t_start_inf
  #  t_end_inf
  #  peak_VL
  #  infectious_threshold
  # OUTPUT:
  #  area under infectiousness curve -- it is not yet normalized!
  
  # Area of triangle: 0.5*base*height
  base <- this_t_end_inf - this_t_start_inf
  height <- this_peak_VL - infectious_threshold
  
  AUC <- 0.5*base*height
  
  return(AUC)
}


# _____________________________________________________________________
#  ---- Functions for analysis
# _____________________________________________________________________

get_infectiousness <- function(this_t) {
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  #
  # OUTPUT: 
  #  infectiousness: infectiousness function over this_t
  infectiousness <- rep(0, length(this_t))
  
  infectious_peak <- this_peak_VL - infectious_threshold
  
  if (!is.na(this_t_start_inf)){
    for (i in 1:length(this_t)){
      if (this_t[i] < this_t_start_inf) {
        infectiousness[i] <- 0
      }
      else if (this_t[i] < this_t_peak) {
        m <- (infectious_peak)/(this_t_peak - this_t_start_inf)
        infectiousness[i] <- m * (this_t[i] - this_t_start_inf)
      }
      else if (this_t[i] <= this_t_end_inf) {
        m <- (-infectious_peak)/(this_t_end_inf - this_t_peak)
        infectiousness[i] <- m * (this_t[i] - this_t_end_inf)
      }
      else {0}
    }
  }
  return(infectiousness)
}

calculate_R_d <- function(t_vec){
  # INPUT:
  #  t_vec: vector of infection ages
  # Global variable:
  #  params:
  # 
  # OUTPUT: 
  #  R_vec: expected reproductive # at the destination for an individual without testing, 
  #         given a time of departure this_t_dep
  
  R_vec <- rep(0, length(t_vec))
  
  # integration_bound <- max(max_t_duration, max_t_endshed)
  
  for (i in 1:(length(t_vec))){
    # R_vec[i] <- normalizing_constant_I0 * composite_trapezoid(get_infectiousness, t_vec[i], max_t)
    R_vec[i] <- normalizing_constant_I0 * composite_trapezoid(get_infectiousness, t_vec[i], this_t_clearance)
  }
  
  return(R_vec)
}

calculate_prob_neg <- function(this_t) {
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  # Global variable:
  #  params:
  #
  # OUTPUT: 
  #  prob_neg: vector of probabilities that a test taken at this_t is negative
  
  # Assuming detectable anytime after t_detect
  
  prob_neg <- rep(0, length(this_t))
  
  for (i in 1:length(this_t)){
    is_detectable <- 0
    if (this_t_detect < this_t[i]){ 
      is_detectable <- 1
    }
    
    prob_neg[i] <- 1 - is_detectable * (1 - failure_rate)
  }
  
  return(prob_neg)
}

get_viralload<- function(this_t) {
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  #  this_t_detect
  #  this_t_peak
  #  this_peak_VL
  #  this_t_clearance
  #  LOD_PCR
  #
  # OUTPUT: 
  #  vl: viral load curve over this_t (i.e., viral genetic material that is detectable by PCR)
  
  vl <- rep(0, length(this_t))
  
  for (i in 1:length(this_t)){
    if (this_t[i] < this_t_detect) {
      vl[i] <- 0
    }
    else if (this_t[i] < this_t_peak) {
      m <- (this_peak_VL - LOD_PCR)/(this_t_peak - this_t_detect)
      vl[i] <- m * (this_t[i] - this_t_detect) + LOD_PCR # point slope form
    }
    else if (this_t[i] <= this_t_clearance) {
      m <- (LOD_PCR - this_peak_VL)/(this_t_clearance - this_t_peak)
      vl[i] <- m * (this_t[i] - this_t_clearance) + LOD_PCR
    }
    else {vl[i] <- 0}
  }
  
  return(vl)
}

get_infectious_period <- function(this_t){
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  # OUTPUT: 
  #  infectious_period: indicator function for when
  #                     VL > infectious threshold
  
  infectious_period <- rep(0, length(this_t))
  
  for (i in 1:length(this_t)){
    if (get_viralload(this_t[i]) >= infectious_threshold){
      infectious_period[i] <- 1
    } else {
      infectious_period[i] <- 0
    }
  }
  
  return(infectious_period)
}

calculate_t_start_and_end_inf <- function(this_t) {
  # INPUT:
  #  infectiousness_threshold (in units of log10 cp/mL or CT)
  # OUTPUT:
  #  t_startshed given 
  inf_period <- get_infectious_period(this_t)
  
  if (sum(inf_period) != 0){
    infectious <- which(inf_period == 1)
    t_start_inf <- this_t[infectious[1]]
    t_end_inf <- this_t[infectious[length(infectious)]]
  } else {
    t_start_inf <- NA
    t_end_inf <- NA
  }
  
  return(c(t_start_inf, t_end_inf))
}

calculate_t_start_and_endshed_Ebola_fatal <- function(this_t) {
  # INPUT:
  #  infectiousness_threshold (in units of log10 cp/mL or CT)
  # OUTPUT:
  #  t_startshed given 
  inf_period <- get_infectious_period_Ebola_fatal(this_t)
  
  if (sum(inf_period) != 0){
    infectious <- which(inf_period == 1)
    t_startshed <- this_t[infectious[1]]
    t_endshed <- this_t[infectious[length(infectious)]]
  } else {
    t_startshed <- NA
    t_endshed <- NA
  }
  
  return(c(t_startshed, t_endshed))
}

get_viralload_Ebola_fatal <- function(this_t) {
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  # Global variable:
  #  params: pathogen specific list containing t_detect (time first detectable by PCR), t_peak, t_endshed, peak_VL
  #
  # OUTPUT: 
  #  vl: viral load curve over this_t (i.e., viral genetic material that is detectable by PCR)
  
  vl <- rep(0, length(this_t))
  
  for (i in 1:length(this_t)){
    if (this_t[i] < this_t_detect) {
      vl[i] <- 0
    }
    else if (this_t[i] < this_t_peak) {
      m <- (this_peak_VL - LOD_PCR)/(this_t_peak - this_t_detect)
      vl[i] <- m * (this_t[i] - this_t_detect) + LOD_PCR
    }
    else if (this_t[i] <= this_t_death) {
      vl[i] <- this_peak_VL
    }
    else {vl[i] <- 0}
  }
  
  return(vl)
}

get_infectious_period_Ebola_fatal <- function(this_t){
  # INPUT:
  #  this_t: vector of time interval, with t=0 as time of exposure
  # OUTPUT: 
  #  infectious_period: indicator function for when
  #                     VL > infectious threshold
  
  infectious_period <- rep(0, length(this_t))
  
  for (i in 1:length(this_t)){
    if (get_viralload_Ebola_fatal(this_t[i]) >= infectious_threshold){
      infectious_period[i] <- 1
    } else {
      infectious_period[i] <- 0
    }
  }
  
  return(infectious_period)
}

compute_time_to_N_infections <- function(people_indices, arrival_times){
  times <- c()
  
  # start with first importation, keep track of transmission chains, append cases caused by that case, sort by time, and  check if we need to correct for importation timing
  for (i in 1:(length(people_indices))) {
    this_Rd <- vec_Rd[people_indices[i]]
    this_infection_age <- vec_infection_age[people_indices[i]]
    
    generation <- 1
    inf_in_this_generation <- vec_num_in_firstgen[people_indices[i]]
    
    while (inf_in_this_generation > 0) {
      # calculate time of this generation
      if (generation == 1){
        length_of_first_generation <- generation_interval - this_infection_age
        if (length_of_first_generation < 0) {
          length_of_first_generation <- 0
        }
      }
      time_of_this_gen <- arrival_times[i] + length_of_first_generation + (generation-1)*generation_interval
      
      # append to times list if appropriate
      if (length(times) < N) {
        times <- c(times, rep(time_of_this_gen, inf_in_this_generation)) 
      } else {
        times <- sort(times)
        if (time_of_this_gen < times[N]) {
          times <- c(times, rep(time_of_this_gen, inf_in_this_generation))
        } else {
          break # break out of while loop
        }
      }
      
      generation <- generation + 1
      next_generation <- rnbinom(inf_in_this_generation, size, prob) # USE KATIE'S TIP TO SPEED THIS UP
      inf_in_this_generation <- sum(next_generation)
    }
    
    if (i == length(people_indices)){
      print("ERROR: need to increase number of people sampled")
    }
    
    # Check if correctly calculated time to first N cases or if we need to correct for next importation
    if (length(times) >= N) {
      #print("hi")
      times <- sort(times)
      times <- times[1:N] 
      if (arrival_times[i+1] > times[N]){
        #print("hello")
        break # out of for loop # CHECK LINE
      }
    }
  }
  return(times[N])
}
