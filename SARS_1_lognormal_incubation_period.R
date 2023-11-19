# Script to convert values of mean and SD for lognormal distribution to meanlog and sdlog to be
# able to sample from rlnorm

# Values from Virlogeux2015
mu_x <- 4.7 # Desired mean
sigma_x <- 4.6 # Desired variance

# Calculate mu and sigma (parameters needed to sample from rlnorm), equations from Wikipedia
mu <- log(mu_x^2/(sqrt(mu_x^2 + sigma_x^2))) # "meanlog"

sigma_squared <- log(1 + sigma_x^2/mu_x^2) #"sdlog"
sigma <- sqrt(sigma_squared)

print(mu)
print(sigma)

# Double check calculations!
# Function that verifies mean and SD with given meanlog (mu) and sdlog (sigma)
logno_moments <- function(meanlog, sdlog) {
  m <- exp(meanlog + (1/2)*sdlog^2)
  s <- exp(meanlog + (1/2)*sdlog^2)*sqrt(exp(sdlog^2) - 1)
  return(list(mean = m, sd = s))
}

logno_moments(mu, sigma)

# Double check directly via sampling
t_symptom <- rlnorm(num_draws, meanlog = 1.211626, sdlog = 0.8196781) 
mean(t_symptom)
sd(t_symptom)
