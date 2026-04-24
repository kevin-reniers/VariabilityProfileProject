model <- 
"
  data {
    int<lower=1> T;               // number of observations (time-points)
    int<lower=1> N;               // number of participants
    int<lower=1> D;               // number of days, per participant
    int<lower=1> S;               // number of sessions, per day, per participant
    array[N, D, S] vector[T] Y;   // reaction time, i.e, Y
  }

  parameters {
    //// Location model parameters ////
    real<lower=0> mu_pop;                     // Mean at the population level
                                              // REMOVED FOR CHOLESKY FACTORIZATION: vector[N] z_mu_subj_dev;                // Subject deviations of the mean
                                              // REMOVED FOR CHOLESKY FACTORIZATION: real<lower=0> mu_subj_sigma;              // Standard deviation of the means at subject level

    matrix[N,D] z_mu_day_dev;                 // Day deviations of the subject mean

    array[N] matrix[D,S] z_mu_ses_dev;        // Session deviations of the day mean
    
    real<lower=-1, upper=1> AR_pop;           // Population mean of AR(1)
                                              // REMOVED FOR CHOLESKY FACTORIZATION: vector[N] z_AR_subj_dev;                // Subject deviation of the population AR(1) parameter
    real<lower=0> AR_subj_sigma;              // Standard deviation of subject's AR deviation from the population mean AR 

    //// Scale model parameters ////
    real<lower=0> psi_trial_pop;              // Residual variance (trial-to-trial variability) at the population level
                                              // REMOVED FOR CHOLESKY FACTORIZATION: vector<lower=0>[N] z_psi_trial_subj_dev;  // Subject deviation (random intercept) of the trial-to-trial standard deviation (residual variance)
                                              // REMOVED FOR CHOLESKY FACTORIZATION: real<lower=0> psi_trial_subj_sigma;       // Standard deviation of the by-subject trial-to-trial SD deviations from the population mean t-to-t SD 
    
    real<lower=0> psi_ses_pop;                // Population estimate ofthe session standard deviation 
                                              // REMOVED FOR CHOLESKY FACTORIZATION: vector<lower=0>[N] z_psi_ses_subj_dev;    // Standardized values (non-centered parametrization) of the subject deviations of the session SD
                                              // REMOVED FOR CHOLESKY FACTORIZATION: real<lower=0> psi_ses_subj_sigma;         // Standard deviation of the session SD
  
    real<lower=0> psi_day_pop;                // Population estimate ofthe day standard deviation 
                                              // REMOVED FOR CHOLESKY FACTORIZATION: vector<lower=0>[N] z_psi_day_subj_dev;    // Standardized values (non-centered parametrization) of the subject deviations of the day SD
                                              // REMOVED FOR CHOLESKY FACTORIZATION: real<lower=0> psi_day_subj_sigma;         // Standard deviation of the day SD
  
    //// Random effects ////                  // (all subject deviations - i.e. for the subject means, AR(1), and variability estimates of trial, ses and day at the subject level)
    matrix[N,5] z;                            // This variable contains all the subject deviations of the population effects (i.e. the random effects) in a standardized form (hence z => z~N(0,1))
    vector<lower=0>[5] sigma_subj;            // This variable contains the standard deviations of the subject deviations. I.e. one SD per vector of subject deviations. 
    cholesky_factor_corr[5] Lcorr_subj;       // Cholesky factor of correlation
  }
  
  transformed parameters {

    //// Cholesky factorization for the subject-level random effects ////
    corr_matrix[5] corr_subj = multiply_lower_tri_self_transpose(Lcorr_subj);         // The correlation matrix. Same as: Lcorr_subj * Lcorr_subj';
    cov_matrix[5] cov_subj = quad_form_diag(corr_subj, sigma_subj);                   // The variance-covariance matrix. 
    matrix[5,5] L_subj = diag_matrix(sigma_subj) * Lcorr_subj;                        // The Cholesky factor of the covariance matrix
    matrix[N,5] subj_dev = z * L_subj;                                                // Subject deviations (random effects)
    
    //// Scale model parameters ////
    // We model these scale parameters on an exponential scale to make estimation easier. 
    // When we take the natural log of an exponential, it can never be lower than 0; 
    // Which is exactly what we want for standard deviations / variances. 
    vector[N] psi_trial_exp = exp( psi_trial_pop + subj_dev[,1] );             // The trial-to-trial SD at the subject level
    vector[N] psi_ses_exp = exp( psi_ses_pop + subj_dev[,2] );                 // Idem session-to-session variability
    vector[N] psi_day_exp = exp( psi_day_pop + subj_dev[,3] );                 // Idem day-to-day variability
    
    //// Location model parameters ////
    // Subject mean: 
    vector[N] mu_subj = mu_pop + subj_dev[,4];                       // The estimated mean at the subject level
    
    // Day mean: 
    matrix[N, D] mu_day = rep_matrix(mu_subj, D) + rep_matrix(log(psi_day_exp), D) .* z_mu_day_dev;    // Estimated mean of days (subject means + subject t-to-t SD * standardized subject day deviations) 
    
    // Session mean: 
    array[N] matrix[D, S] mu_ses; 
    for (n in 1:N) {
      mu_ses[n] = rep_matrix(mu_day[n]', S) + log(psi_ses_exp[n]) * z_mu_ses_dev[n];                   // Estimated mean of sessions (subject means + subject t-to-t SD * standardized subject session deviations) 
    }
    
    // Autocorrelation AR(1): 
    vector[N] AR = AR_pop + subj_dev[,5]; 
  }
  
  model {
    // Priors: 
    
    //// Scale model ////
    psi_trial_pop ~ normal(0, 3); 
    psi_ses_pop ~ normal(0, 3); 
    psi_day_pop ~ normal(0, 3); 

    //// Location model //// 
    mu_pop ~ normal(0, 3);
    AR_pop ~ normal(0, 0.5);

    //// Random effects ////
    to_vector(z) ~ std_normal();                    // All the random effects (subject mean, AR and variabilities at the three levels) are standardized and come from a standard normal distribution
    L_subj ~ lkj_corr_cholesky(1);                  // Uniform distribution (in the correlation matrix space) of an LKJ prior on the Cholesky factor. The higher the lkj parameter, the more the correlations are pulled to 0. 
    sigma_subj ~ cauchy(0, 2.5);                    // Prior on the standard deviations of the random effects 

    //// Estimating ////
    
    for (n in 1:N) {
      z_mu_day_dev[n] ~ std_normal(); 
      
      for (d in 1:D) {
        z_mu_ses_dev[n][d] ~ std_normal(); 
      
        for (s in 1:S) {
          for (t in 2:T) {
            target += normal_lpdf(Y[n][d][s][t] | mu_ses[n][d][s] + AR[n] * (Y[n][d][s][t-1] - mu_ses[n][d][s]), psi_trial_exp[n]);
          } // End of trial loop
        
        } // End of session loop 
      
      } // End of day loop
      
    } // End of participant loop
      
  } // End of model
  
  generated quantities {
    // Reconstruct the true psi estimates by taking the natural log of the exponentiated scale estimates: 
    vector[N] psi_trial = log(psi_trial_exp); 
    vector[N] psi_ses = log(psi_ses_exp); 
    vector[N] psi_day = log(psi_day_exp); 
  }
"