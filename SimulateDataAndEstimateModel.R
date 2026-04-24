SimulateDataAndEstimateModel <- function(reg, sim) {
  print(reg) # For some reason, for the function to work in the cluster I need to pass an argument. The argument itself does nothing! Just a bug work around. 
  print(sim)
  
  require(rstan)
  require(lattice)
  require(ggplot2)
  require(tidyr)
  require(dplyr)
  require(MASS)
  
  folder <- "/project/3017084.01/Analysis/Kevin/Analysis/ClusterSimulationFunctions/"
  # Load in the new method simulation function from the following file: 
  source(paste0(folder, "SimulationCode_New_120126.R"))
  source(paste0(folder, "4lvl_AR_RandCorr_Model_170426.R"))
  
  # Use multiple cores for sampling. NOTE: put this option after loading 'rstan', in this simulation file - which is loaded by the cluster script. 
  options(mc.cores = parallel::detectCores())
  
  ### CODEC SIMPLE SD ESTIMATES ###
  # From the WAM task (in seconds)
  CODEC_trial <- 0.319
  CODEC_trial_FEsd <- 0.067
  CODEC_ses <- 0.076
  CODEC_ses_FEsd <- 0.055
  CODEC_day <- 0.101
  CODEC_day_FEsd <- 0.048
  CODEC_mean <- 0.603
  
  ### DECLARE VARIABLES ###
  n_p <- 100
  
  # Trial level: 
  n_trial = 100
  mean_trial = rep(CODEC_mean, n_p); mean_trial
  #sd_trial =  rep(CODEC_trial, n_p) + 0.1*rnorm(n_p, 0, 1)
  
  # Session level: 
  n_session = 3    # Number of sessions per day! 
  #sd_session = 0.33 * sd_trial + 0.1*rnorm(n_p, 0, 1)
  #n_total_session = n_day * n_session
  
  # Day level: 
  n_day = 5
  #sd_day = 0.33 * sd_trial + 0.1*rnorm(n_p, 0, 1)

  # cor(sd_trial, sd_session)
  # cor(sd_trial, sd_day)
  # cor(sd_day, sd_session)
  
  # Obtain random values based on a covariance matrix with correlation r, and empirical SD's from a part of the CODEC data
  r = 0.4
  # values_for_sd <- abs( mvrnorm(n = n_p, mu = c(CODEC_trial, CODEC_ses, CODEC_day), Sigma = matrix(c(CODEC_trial_FEsd^2, r*CODEC_trial_FEsd*CODEC_ses_FEsd, r*CODEC_trial_FEsd*CODEC_day_FEsd, 
  #                                                                                              r*CODEC_trial_FEsd*CODEC_ses_FEsd, CODEC_ses_FEsd^2, r*CODEC_ses_FEsd*CODEC_day_FEsd, 
  #                                                                                              r*CODEC_trial_FEsd*CODEC_day_FEsd, r*CODEC_ses_FEsd*CODEC_day_FEsd, CODEC_day_FEsd^2), 
  #                                                                                            nrow = 3, byrow=T)) ) # The absolute value is a super ghetto way of making sure there are no negative sd's
  
  ##################################### :Le Chat's answer as to how to get non-negative values with the use of log transformations - which is less ghetto then the method above 
  # Means for log-SDs (set to log of desired geometric means)
  # For example, if you want the geometric mean of the SDs to be 1, use log(1) = 0
  mu_log <- log(c(CODEC_trial, CODEC_ses, CODEC_day))  # Adjust if you want different geometric means
  
  # Covariance matrix for log-SDs
  Sigma_log <- matrix(
    c(
      log(1 + CODEC_trial_FEsd^2), r * sqrt(log(1 + CODEC_trial_FEsd^2) * log(1 + CODEC_ses_FEsd^2)), r * sqrt(log(1 + CODEC_trial_FEsd^2) * log(1 + CODEC_day_FEsd^2)),
      r * sqrt(log(1 + CODEC_trial_FEsd^2) * log(1 + CODEC_ses_FEsd^2)), log(1 + CODEC_ses_FEsd^2), r * sqrt(log(1 + CODEC_ses_FEsd^2) * log(1 + CODEC_day_FEsd^2)),
      r * sqrt(log(1 + CODEC_trial_FEsd^2) * log(1 + CODEC_day_FEsd^2)), r * sqrt(log(1 + CODEC_ses_FEsd^2) * log(1 + CODEC_day_FEsd^2)), log(1 + CODEC_day_FEsd^2)
    ),
    nrow = 3,
    byrow = TRUE
  )
  
  # Generate log-SDs
  log_SDs <- mvrnorm(
    n = n_p,
    mu = mu_log,
    Sigma = Sigma_log
  )
  
  # Exponentiate to get SDs (ensures positivity)
  values_for_sd <- exp(log_SDs)
  #################################################
  
  # Check correlations
  cor(values_for_sd[,1], values_for_sd[,2])
  cor(values_for_sd[,1], values_for_sd[,3])
  cor(values_for_sd[,2], values_for_sd[,3])
  
  # Input these values into
  sd_trial <- values_for_sd[,1]
  sd_session <- values_for_sd[,2]
  sd_day <- values_for_sd[,3]
  
  # Plot as a check 
  plot(sd_trial)
  plot(sd_session)
  plot(sd_day)
  
  # Trend and AR beta coefficients
  beta_trend = rep(0, n_p) #+ 0.1*rnorm(n_p); beta_trend
  beta_AR = rep(0, n_p) + 0.2*rnorm(n_p); beta_AR
  beta_AR[(beta_AR >= .9) | (beta_AR <= -.9)] <- 0
  beta_grandTrend = rep(0, n_p) #+ 0.1*rnorm(n_p); beta_grandTrend
  noisy_trend = FALSE
  
  # Simulate the data based on the above parameters. 
  # The methods returns a list of three data frames: data without trend and AR, data with only trend and data with both trend and AR.
  # You have to select this correct data frame by calling it from the method return object with $data, $data_trend or $data_AR
  
  # For now, do this for 3 children (parameters defined above)
  data <- array(NA, dim=c(n_p, n_day, n_session, n_trial))
  
  for (n in 1:n_p) {  
    data[n,,,] <- simulateDataNewMethod(n_day=n_day, sd_day=sd_day[n], 
                          n_session=n_session, sd_session=sd_session[n], 
                          n_trial=n_trial, mean_trial=mean_trial[n], sd_trial=sd_trial[n], 
                          beta_trend=beta_trend[n], beta_grandTrend=beta_grandTrend[n], beta_AR=beta_AR[n], noisy_trend=noisy_trend)$data
  }  
 
  # Visualise the generated data per participant (for the first 5 participants)
  for (n in 1:5) {
    plot(as.vector(aperm(data[n,,,], c(3,2,1))))
  }
  
  # Create indices for each dimension
  participant <- rep(1:n_p, each = n_day * n_session * n_trial)
  day <- rep(rep(1:n_day, each = n_session * n_trial), times = n_p)
  session <- rep(rep(1:n_session, each = n_trial), times = n_p * n_day)
  trial <- rep(1:n_trial, times = n_p * n_day * n_session)
  running_trial <- rep(1:(n_trial * n_day * n_session), times = n_p)
  
  # Flatten the array values
  values <- as.vector(aperm(data[,,,], c(4,3,2,1)))
  
  # Create the data frame
  data_df <- data.frame(
    Participant = participant,
    Day = day,
    Session = session,
    Trial = trial,
    RunningTrial = running_trial, 
    RT = values
  )
  
  # Create a named vector of labels
  labels <- sapply(1:length(beta_AR), function(i) {
    paste0("sd_trial=", round(sd_trial[i], digits=2),
           ", sd_ses=", round(sd_session[i], digits=2), ", sd_day=", round(sd_day[i], digits=2), 
           ", AR=", round(beta_AR[i], digits=2), ", grandT=", round(beta_grandTrend[i], digits=2))
  }, USE.NAMES = FALSE)
  
  # Assign names to the labels (e.g., "1", "2", "3", ...)
  names(labels) <- as.character(1:length(labels))
  my_labeller <- as_labeller(labels)
  
  # Make factors out of the sessions and days
  data_df$Day <- as.factor(data_df$Day)
  data_df$Session <- as.factor(data_df$Session)
  
  # Calculate averages per session for the horizontal session mean lines in the plot
  df_session_mean <- data_df %>%
    group_by(Participant, Session, Day) %>%
    summarise(mean = mean(RT), 
              min_trial = min(RunningTrial), 
              max_trial = max(RunningTrial)) %>%
    ungroup()
  
  # Calculate averages per day for the horizontal day mean lines in the plot
  df_day_mean <- data_df %>%
    group_by(Participant, Day) %>%
    summarise(mean = mean(RT), 
              min_trial = min(RunningTrial), 
              max_trial = max(RunningTrial)) %>%
    ungroup()
  
  ############### FIT THE MODEL ###############
  fit <- stan(model_code = model,
              data = list(Y=data, T=n_trial, S=n_session, D=n_day, N=n_p), 
              chains = 1, 
              iter = 30, init_r = 0.5 ) # init_r is to reduce the initialisation range, which is necessary for the AR parameter. Now Stan randomly initialises between -0.5 and 0.5. 
  
  pars <- summary(fit)$summary
  pars
  
  #############################################
  
  # Extract parameter estimates 
  psi_trial <- pars[startsWith(rownames(pars), 'psi_trial['),]
  psi_trial_means <- psi_trial[,1]
  densityplot(psi_trial_means)
  
  psi_ses <- pars[startsWith(rownames(pars), 'psi_ses['),]
  psi_ses_means <- psi_ses[,1]
  densityplot(psi_ses_means)
  
  psi_day <- pars[startsWith(rownames(pars), 'psi_day['),]
  psi_day_means <- psi_day[,1]
  densityplot(psi_day_means)
  
  AR <- pars[startsWith(rownames(pars), 'AR['),]
  AR_means <- AR[,1]
  densityplot(AR_means)
  
  correlations <- pars[startsWith(rownames(pars), 'corr_subj['),]; correlations
  
  densityplot(correlations)
  
  # Plot results
  combined <- cbind(psi_trial_means, sd_trial, psi_ses_means, sd_session, psi_day_means, sd_day, AR_means, beta_AR)
  colnames(combined) <- c('trial.est', 'trial.input', 'ses.est', 'ses.input', 'day.est', 'day.input', 'AR.est', 'AR.input')
  combined <- as.data.frame(combined)
  
  with(combined, cor.test(trial.est, trial.input))
  with(combined, cor.test(ses.est, ses.input))
  with(combined, cor.test(day.est, day.input))
  
  with(combined, cor.test(trial.est, ses.est))
  with(combined, cor.test(trial.est, day.est))
  with(combined, cor.test(ses.est, day.est))

  with(combined, cor.test(AR.est, AR.input))
  
  # Plot input versus estimates 
  p_psi_trial <- ggplot(data=combined, aes(x=trial.input, y=trial.est)) + geom_point() + geom_smooth(method='lm', se=F) + geom_abline(aes(intercept=0, slope=1))
  p_psi_trial
  
  p_psi_ses <- ggplot(data=combined, aes(x=ses.input, y=ses.est)) + geom_point() + geom_smooth(method='lm', se=F) + geom_abline(aes(intercept=0, slope=1))
  p_psi_ses
  
  p_psi_day <- ggplot(data=combined, aes(x=day.input, y=day.est)) + geom_point() + geom_smooth(method='lm', se=F) + geom_abline(aes(intercept=0, slope=1))
  p_psi_day
  
  p_AR <- ggplot(data=combined, aes(x=AR.input, y=AR.est)) + geom_point() + geom_smooth(method='lm', se=F) + geom_abline(aes(intercept=0, slope=1))
  p_AR
  
  # Create a list of the diagnostic plots
  plots <- list(p_psi_trial, p_psi_ses, p_psi_day, p_AR)
  
  # Return the original parameters of the simulation as well as the model results
  parameter_list <- list(n_day=n_day, sd_day=sd_day, 
                         n_session=n_session, sd_session=sd_session, 
                         n_trial=n_trial, mean_trial=mean_trial, sd_trial=sd_trial, 
                         beta_trend=beta_trend, beta_grandTrend=beta_grandTrend, beta_AR=beta_AR, noisy_trend=noisy_trend)
  return_list <- list(summary, parameter_list, fit, model, combined, plots)
  return(return_list)
}