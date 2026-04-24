require(lattice)

# n_day=n_day
# sd_day=sd_day[1]
# n_session=n_session
# sd_session=sd_session[1]
# n_trial=n_trial
# mean_trial=mean_trial[1]
# sd_trial=sd_trial[1]
# beta_trend=beta_trend[1]
# beta_grandTrend=beta_grandTrend[1]
# beta_AR=beta_AR[1]
# noisy_trend=noisy_trend

####################

simulateDataNewMethod <- function(n_day, sd_day, n_session, sd_session, n_trial, mean_trial, sd_trial, beta_trend, beta_grandTrend, beta_AR, noisy_trend) {
  
  # Create a matrix to store the randomly sampled deviations in mean on the SESSION level
  mu_dev_sim_session <- array(NA, dim=c(n_session, n_day))
  # Create a matrix to store the randomly sampled deviations in mean on the DAY level
  mu_dev_sim_day <- array(NA, dim=c(n_day))
  
  # Create an array for the data across sessions and days
  data <- array(NA, dim=c(n_day, n_session, n_trial))
  data_grandTrend <- array(NA, dim=c(n_day, n_session, n_trial))
  
  for (d in 1:n_day) {
    # Randomly sample a deviation for this day
    # We use the standard deviation of the day and a mean of 0. 
    mu_dev_sim_day[d] <- rnorm(1, mean = 0, sd = sd_day)
    
    # Loop through the number of sessions and create a n_trial long array of RT's for one session, n_session times. 
    for (s in 1:n_session) {
      
      # Randomly sample a deviation for this session
      # We use the standard deviation of the session and a mean of 0. 
      mu_dev_sim_session[s,d] <- rnorm(1, mean = 0, sd = sd_session)
      
      # Create a mean variable with deviation
      mean_with_dev = mean_trial + mu_dev_sim_session[s,d] + mu_dev_sim_day[d]
      
      # Generate trial data
      meanlog_trial = log(mean_with_dev^2 / sqrt(sd_trial^2 + mean_with_dev^2))
      sdlog_trial = sqrt(log(1 + (sd_trial^2 / mean_with_dev^2)))
      # Generate the first trial (no AR)
      data[d,s,1] = rlnorm(1, meanlog = meanlog_trial, sdlog = sdlog_trial)
      # Then loop over the remaining trials 
      for (t in 2:n_trial) {
        data_trial_t <- rlnorm(1, meanlog = meanlog_trial, sdlog = sdlog_trial) 
        data[d,s,t] <- ((1 - abs(beta_AR)) * data_trial_t ) + ( beta_AR * data[d,s,(t-1)] )
      }
      
      # Should be add a noisy trend per session? This noise has mean 0 and sd = 0.1, scaled by the size of the trend
      if (noisy_trend == TRUE) {
        trend_noise <- beta_trend*rnorm(1, 0, 0.1)
      } else {
        trend_noise <- 0
      }
      
      # Add a trend to this data
      # We centre this trend to keep the mean trial variable the mean of the RT's across trials 
      trend <- scale(1:n_trial, scale = F) * (beta_trend + trend_noise) # Add random noise to the trend
      data[d,s,] <- data[d,s,] + trend
    }
  }
  
  # Add a grand trend to this data. We again centre this trend data to keep the mean of each session similar to the input. 
  if (beta_grandTrend != 0) {
    grandTrend <- scale(1:(n_trial*n_session*n_day), scale = F) * (beta_grandTrend)
    grandTrend_array <- aperm(array(grandTrend, dim=c(n_trial, n_session, n_day)), c(3, 2, 1)) # Force the 'grandTrend' vector into an array by first filling in trials, then sessions and then days. Then reorder these dimensions using 'aperm' to our original format of [day, session, trial]
    data_grandTrend <- data + grandTrend_array
  } else {
    data_grandTrend <- data
  }
  
  results <- list(data, data_grandTrend, mu_dev_sim_day, mu_dev_sim_session)
  names(results) <- c("data", "data_grandTrend", "mu_dev_sim_day", "mu_dev_sim_session")
  
  return(results)
}

### Run a simulation to see if our simulation code works

calculateSimpleSD <- function(data) {
  ## Simulate data for one participant
  ## Obtain Session SD
  # Obtain mean performance over trials for each session
  session_means <- apply(data, c(1, 2), mean)
  # Then, calculate the SD across session 1, 2 and 3 for each day separately
  session_sds <- apply(session_means, 1, sd); session_sds
  # Lastly, average these SD's to obtain the session SD estimate based on simple SD's
  session_sd_grand <- mean(session_sds); session_sd_grand

  ## Obtain Day SD
  # Get the mean RT's per day
  day_means <- apply(data, 1, mean); day_means # Identical to: apply(session_means, 1, mean)
  # Calculate the SD over these means
  day_sd_grand <- sd(day_means); day_sd_grand

  ## Obtain the Trial SD
  trial_sds <- apply(data, c(1, 2), sd)
  trial_sd_grand <- mean(trial_sds); trial_sd_grand

  results <- array( c(trial_sd_grand, session_sd_grand, day_sd_grand), dimnames = list(c('trial_sd', 'session_sd', 'day_sd')) )
  
  return(results)
}

# n_sims <- 10000
# values_sim <- array(dim = c(n_sims, 3), dimnames = list(c(1:n_sims), c('trial_sd', 'session_sd', 'day_sd')))
# 
# for (n in 1:n_sims) {
#   ### Simulate data for one participant
#   data <- simulateDataNewMethod(n_day=n_day, sd_day=sd_day, 
#                                 n_session=n_session, sd_session=sd_session, 
#                                 n_trial=n_trial, mean_trial=mean_trial, sd_trial=sd_trial)
#   
#   ## Obtain Session SD 
#   # Obtain mean performance over trials for each session
#   session_means <- apply(data, c(1, 2), mean)
#   # Then, calculate the SD across session 1, 2 and 3 for each day separately
#   session_sds <- apply(session_means, 1, sd); session_sds
#   # Lastly, average these SD's to obtain the session SD estimate based on simple SD's 
#   session_sd_grand <- mean(session_sds); session_sd_grand
#   
#   ## Obtain Day SD
#   # Get the mean RT's per day
#   day_means <- apply(data, 1, mean); day_means # Identical to: apply(session_means, 1, mean)
#   # Calculate the SD over these means
#   day_sd_grand <- sd(day_means); day_sd_grand
#   
#   ## Obtain the Trial SD
#   trial_sds <- apply(data, c(1, 2), sd)
#   trial_sd_grand <- mean(trial_sds); trial_sd_grand
# 
#   ### Save the values in an array 
#   values_sim[n, ] <- c(trial_sd_grand, session_sd_grand, day_sd_grand)
# }
# 
# # Check if we get proper output, like we specified in the input
# array(c(sd_trial, sd_session, sd_day), dimnames = list(c('trial_sd', 'session_sd', 'day_sd')))
# apply(values_sim, 2, mean)
# apply(values_sim, 2, densityplot)
# 
# # We find that structurally there is a deviation between our input and output SD's. This is most likely due to the lognormal distribution. 
# # When the ratio between the mean and the SD approaches 1, this de- or inflation of the SD estimates compared to input becomes larger. 
# # For now, when we input normal values, we can ignore this. This code is better than the rtruncnorm() simulation code where we just cut off 
# # <0 values, which greatly impacts our SD estimates. Way more then now! 