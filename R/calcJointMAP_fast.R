#' @title calcJointMAP_fast
#' @author Oyvind Bleka
#' @description Joint optimization of theta and MAE along with a penalty for MAE
#' @param samples A list of samples (evidence) with structure [[samplename]][[locus]] = list(adata,...)
#' @param kit shortname of kit: Obtained from getKit()
#' @param AT The analytical threshold given. Used when considering probability of allele drop-outs.
#' @param hyppar_tau Hyperparameters for tau Prior (inv-gamma)
#' @param verbose Whether to print progress of optimization

#Function that performs a joint optimization of theta and MAE along with a penaalty for MAE
#NOTE: THIS IS A SIMPLE MODEL (DOES NOT UTILIZE FULL MODEL)
#3-step block coordinate:
#Step 1: Update theta given MAE and tau,
#Step 2: Update MAE given theta and tau,
#Step 3: Update tau given MAE (independent of theta)
calcJointMAP_fast = function(samples, kit, AT, hyppar_tau=c(1,1), verbose = FALSE) {
  max_iter = 1000 #give max number of coordinate block updates
  warmup_iters = 1
  min_sigma2 = 1e-10 #uncertainty cannot go below this (prevent zero variance)
  sigma_init = "mad" #robust inference of sigma param
  sigma_update_iter = 1
  tol = 1e-8
  if(is.null(kit)) stop("Not implemented for no kit")
    
  #OBTAIN DATA TO USE IN THE ALGORITHM:
  imputeDropout = AT/2 #value to impute if marker dropout
  popFreq = list()
  for(loc in names(samples[[1]])) popFreq[[loc]] = setNames(1,"99")
  c = prepareC(1,samples,popFreq, NULL, NULL, NULL, kit,FALSE,FALSE, AT, 0,0,0,NULL,NULL, NULL, FALSE, FALSE)
  M = c$nMarkers
  markerDat = .getSummaryVector(c) #Obtain sumPH per marker and  (avg(Frag-size) - 125)/100 (transformed)
  markerDat[markerDat[,1]==0,1] = imputeDropout #impute zeros first
  S_m = markerDat[,1] #this is the response vector (before log-transformed)
  x_m = markerDat[,2] #what degradation depends on (regression)
  
  #Obtain start values of tau and define hyperparameter:
  MAEhat = estimateMAE(samples, kit=kit, useEmpirical=TRUE,imputeDropout=imputeDropout)#, verbose=FALSE, showPlot=FALSE,
  MAEhat = MAEhat[rownames(markerDat)] #order correctly
#  names(MAEhat)==rownames(markerDat)
#  barplot(MAEhat)
  
  tauMax <- tauhat <- sd(log(MAEhat)) #also obtain start value for tau
   #curve( extraDistr::dinvgamma(x,alpha = hyppar_tau[1],beta=hyppar_tau[2]),from=0,to=2);abline(v=tauhat,lty=2,col=2)    
  
  #sigma_tau <- round(tauMax / qnorm((0.9 + 1)/2),2)  #solution is given exact
  #if(verbose) print(paste0("Calibrated hyperparam of tau: ",paste0(round(sigma_tau,2),collapse="/")))
#  curve( extraDistr::dhnorm(x, sigma = sigma_tau),from=0,to=sigma_tau*10)    
  
  
  # Fast joint MAP for degradation + MAE using log(S_m) model
  # Model:
  #   y_m = log(S*_m) = alpha + delta * x_m + a_m + eps_m,  eps ~ N(0, sigma^2)
  #   a_m = log(A_m) ~ N(0, tau^2),   tau ~ Half-Normal(0, sigma_tau^2)
  #
  # Identifiability handled by centering a each iteration: sum(a)=0
  # and shifting alpha accordingly.
  
  #fast_joint_map_sums_lognormal <- function(S_m, x_m,
  y <- log(S_m) #log-transform
  M = length(M) #number of markers
  # Center x for stability; keep original for output
  x_center <- mean(x_m)
  x <- x_m - x_center
  
  # Robust scale helper
  mad_scale <- function(v) {
    # base::mad defaults to constant=1.4826, which converts MAD->sigma under normality
    max(mad(v, constant = 1.4826), sqrt(min_sigma2))
  }
  
  # OLS update for (alpha, delta) given a
  update_alpha_delta <- function(y, x, a) {
    z <- y - a
    xbar <- mean(x); zbar <- mean(z)
    Sxx <- sum((x - xbar)^2)
    if (Sxx <= 0) stop("x has zero variance after centering; cannot estimate degradation slope.")
    delta_new <- sum((x - xbar) * (z - zbar)) / Sxx
    alpha_new <- zbar - delta_new * xbar
    c(alpha = alpha_new, delta = delta_new)
  }
  
  # One iteration update of (alpha, delta, a, tau2) given fixed sigma2
  one_iter <- function(alpha, delta, a, tau2, sigma2) {
    # 1) (alpha, delta) | a
    ad <- update_alpha_delta(y, x, a)
    alpha <- ad["alpha"]; delta <- ad["delta"]
    
    # 2) a | (alpha, delta, tau2, sigma2): a = lambda * residual
    r <- y - (alpha + delta * x)
    lambda <- tau2 / (tau2 + sigma2)
    a <- lambda * r
    
    # 3) identifiability: center a and shift alpha
    a_bar <- mean(a)
    a <- a - a_bar
    alpha <- alpha + a_bar
    
    # 4) tau2 | a inv-gamma prior (closed form MAP)
    SS <- sum(a^2)
    tau2 <- (hyppar_tau[2] + 0.5*SS) / (hyppar_tau[1] + M/2 + 1) #update assuming inv-gamma
    #tau2 <- (sigma_tau^2 / 2) * (-M + sqrt(M^2 + (4 * S) / (sigma_tau^2))) #If assuming Half-normal
    tau2 <- max(tau2, 1e-16)
    
    list(alpha = alpha, delta = delta, a = a, tau2 = tau2, lambda = lambda)
  }
  
  # --- Initialize alpha/delta from OLS ignoring a ---
  fit0 <- lm(y ~ x)
  alpha <- unname(coef(fit0)[1])
  delta <- unname(coef(fit0)[2])
  a <- rep(0, M)
  
  # --- Initialize sigma2 from residuals of y ~ 1 + x ---
  r0 <- y - (alpha + delta * x)
  sigma0 <- if (sigma_init == "mad") mad_scale(r0) else max(sd(r0), sqrt(min_sigma2))
  sigma2 <- max(sigma0^2, min_sigma2)
  
  # --- Initialize tau2 ---
  # use centered residuals as initial a, then tau from its spread
  a0 <- r0
  a0 <- a0 - mean(a0)
  tau2 <- sd(a0)^2
  
  # --- Phase 1: warmup with sigma2 fixed at sigma0^2 ---
  for (it in seq_len(sigma_update_iter)) {
    out <- one_iter(alpha, delta, a, tau2, sigma2)
    alpha <- out$alpha; delta <- out$delta; a <- out$a; tau2 <- out$tau2
  }
  
  # --- One-time sigma2 update (robust by default) then freeze ---
  resid <- y - (alpha + delta * x + a)
  sigma1 <- mad_scale(resid) #use mad approach
   #else max(sd(resid), sqrt(min_sigma2))
  sigma2 <- max(sigma1^2, min_sigma2)
  if (verbose) cat(sprintf("Sigma updated once: sigma=%.4g (now frozen)\n", sqrt(sigma2)))

  # --- Phase 2: iterate to convergence with sigma2 frozen ---
  final_max_change <- NA_real_
  it_total <- warmup_iters
  
  for (k in seq_len(max_iter - warmup_iters)) {
    it_total <- it_total + 1L
    
    alpha_old <- alpha
    delta_old <- delta
    a_old <- a
    tau2_old <- tau2
    
    out <- one_iter(alpha, delta, a, tau2, sigma2)
    alpha <- out$alpha; delta <- out$delta; a <- out$a; tau2 <- out$tau2
    
    max_change <- max(
      abs(alpha - alpha_old),
      abs(delta - delta_old),
      max(abs(a - a_old)),
      abs(tau2 - tau2_old)
    )
    final_max_change <- max_change
    
    if (verbose && (it_total %% 10 == 0 || max_change < tol)) {
      cat(sprintf("Iter=%d | max_change=%.3e | delta=%.4g | tau=%.4g | lambda=%.3f\n",
                  it_total, max_change, delta, sqrt(tau2), out$lambda))
    }
    if (max_change < tol) break
  }
  
  #OBTAINING ESTIMATED MAE
  A_hat <- exp(a)
  A_hat = A_hat/mean(A_hat) #ensure mean is zero
  #if(verbose) plot(MAEhat,A_hat);abline(a=0,b=1)
  lambda_final <- tau2 / (tau2 + sigma2)
  beta = exp(delta) #obtain estimated degradation (IMPORTANT)
  
  ret = list(MAE=A_hat, MAEinit=MAEhat, beta=beta, tau=sqrt(tau2), sigma=sqrt(sigma2), lambda=lambda_final, niter=it_total,
             y = y, xm=x_m, x_center = x_center, x=x)

}

  # NOTE: The returned "converged" above is a placeholder because we didn't store
  # the final max_change. If you want, add a variable to track it and return TRUE/FALSE.
