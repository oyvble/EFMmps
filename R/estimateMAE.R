#' @title estimateMAE
#' @author Oyvind Bleka
#' @description Estimates Marker Amplification efficiency (MAE)
#' @details Estimating MAE using Variational inference (VI) where ELBO is optimized using torch
#' @param samples A list of samples (evidence) with structure [[samplename]][[locus]] = list(adata,...)
#' @param kit shortname of kit: Obtained from getKit(). Used to correct for degradation
#' @param useEmpirical Whether to return simple empirical estimates
#' @param imputeDropout optional value to impute empty markers
#' @param omega_max Maximum allowed value of omega (PH.variability): Hyperparameter of omega prior.
#' @param options Options to use in the VI iterations (list)
#' @param verbose Whether to print progress of optimization
#' @param seed set seed for reproducibility
#' @param seed set seed for reproducibility
#' @param MAEshrink Shrinkage value to the empirical method
#' @param sumY Sum reads per marker (can be given optionally)
#' @return Estimated MAE (based on MAP or posterior mean based on MC)
#' @export 


#showPlot=T;useEmpirical=TRUE
#useMAP=T; verbose=T;options = list(num_samples=1e4,maxIter=1000,stepBatch=50, stopTol=0.01) ;seed=NULL
estimateMAE = function(samples=NULL, kit=NULL, useEmpirical=TRUE,imputeDropout=NULL,omega_max=0.5 ,
                       options = list(num_samples=1e4,maxIter=1000,stepBatch=50, stopTol=0.001),
                       verbose=FALSE, seed=NULL, MAEshrink=0, sumY=NULL) {
  if(!is.null(seed)) set.seed(seed)
  
  #obtain vector for all data
  if(is.null(sumY)) {
    if(is.null(samples)) stop("samples argument must be provided.")
    sumY = .estimateMAE_helper(samples,kit) #call other function first
  }
  if(is.null(imputeDropout)) {
    sumY[sumY==0] = min(sumY[sumY>0])/2 #set as the smallest observed/2
  } else {
    sumY[sumY==0] = imputeDropout
  }
  
  #Obtain empirical estimate of MAE: And apply shrinkage if given
  markers = names(sumY)
  logS = log(sumY) #take logarithm
  logA_raw <- logS - mean(logS)                 # mean(logA_raw)=0  (geom mean = 1)
  logA_shr <- logA_raw / (1 + MAEshrink)        # shrink toward 0
  MAEmarker <- exp(logA_shr)                    # geom mean still 1 automatically
  names(MAEmarker) = markers #add names to the values
  if(useEmpirical) return(MAEmarker)
  
  ##############################  
  #CONTINUE WITH ELBO ALGORITHM#
  ##############################  
  
  require(torch)
  #Prefit model parameters:
  theta0 = fitgammamodel(sumY)
  mu0 = theta0[1] #assume known (already good guess)
  omega_max = 0.5 #theta0[2] #this is used as maximum of omega (part of ELBO)
  nMarkers <- length(sumY)
  
  #PERFORM ELBO USING TORCH
  num_samples = options$num_samples
  maxIter = options$maxIter
  stepBatch = options$stepBatch
  stopTol = options$stopTol
  mu0_torch = torch_tensor(mu0)
  y_torch = torch_tensor(sumY)
  logy_torch =torch_log(y_torch)
  
  #  num_samples=1e4
  # Initialize variational parameters (requires_grad = TRUE for optimization)
  mu <- torch::torch_zeros(nMarkers, requires_grad = TRUE)
  #mu = torch_tensor(MAEmarker,requires_grad = TRUE)
  log_sigma <- torch::torch_zeros(nMarkers, requires_grad = TRUE)
  
  # Initialize model parameters
  w <- torch::torch_tensor(0.0, requires_grad = TRUE)  # Unbounded parameter for omega
  log_tau <- torch::torch_tensor(0.0, requires_grad = TRUE)    # log(tau) for positivity
  
  # Define optimizer (all parameters together)
  optim <- torch::optim_adam(params = list(mu, log_sigma, w, log_tau), lr = 0.01)
  
  # Placeholder for actual log-likelihood function: log p(data | theta, A)
  torch_logPIconst = torch::torch_log(2 * pi) #used several places
  
  # Training loop
  A_map_prev = mu
  for (step in seq_len(maxIter)) {
#  step=1
    optim$zero_grad()
    
    sigma <- torch::torch_exp(log_sigma)
    tau <- torch::torch_exp(log_tau)
    omega <- omega_max * torch::torch_sigmoid(w)  # ω in (0, ω_max)
    scale <- mu0_torch * omega^2
    
    #Perform sampling first: REPARAMETERIZING OF MAE (RESTRICTION TRICK)
    epsilon <- torch::torch_randn(c(num_samples, nMarkers))
    Z <- mu$unsqueeze(1) + sigma$unsqueeze(1) * epsilon
    Zc <- Z - torch_mean(Z, dim = 2, keepdim = TRUE)  # subtract mean across markers
    A  <- torch_exp(Zc) #gives geometric mean = 1 (consistent with prior)
    #expZ <- torch_exp(Z)
    #A <- expZ / torch_mean(expZ, dim = 2, keepdim = TRUE)  # dim=[num_samples, nMarkers]
    
    #I) Compute log p(data | theta, A): DATA LIKELIHOOD
    shape <- A * 2 / (omega^2)
    log_p_data <- (shape - 1) * logy_torch - y_torch / scale -
      torch_lgamma(shape) - shape * torch_log(scale)
    log_p_data_sum <- torch::torch_sum(log_p_data, dim = 2)  # dim=[num_samples]
    
    #II) PRIOR log p(Z | 0, tau): (PRIOR FOR MAE)
    log_pZ <- -0.5 * torch::torch_sum( torch_logPIconst + torch_log(tau) + (Z^2) / tau, dim = 2 )  # dim=[num_samples]
    
    #III) Posterior log q(Z | mu, sigma): APPROXIMATION OF POSTERIOR OF MAE (mean-field)
    log_qZ <- -0.5 * torch::torch_sum( torch_logPIconst + 2 * log_sigma$unsqueeze(1) + 
                                  ((Z - mu$unsqueeze(1))^2) / sigma$unsqueeze(1)^2, dim = 2)  # dim=[num_samples]
    
    #IV) Prior on w (Normal(0, 1)): PRIOR OF w (not same as omega)
    log_p_w <- -0.5 * (w^2 + torch_logPIconst) #dim=1 (constant)
    
    elbo_samples <- log_p_data_sum + log_pZ - log_qZ  # [S]
    elbo <- torch_mean(elbo_samples) + log_p_w
    
    loss <- -elbo  # Maximize ELBO = minimize -ELBO
    loss$backward()
    optim$step()
    
    #MAP estimates:
    A_map <- {
      Zc <- mu - torch_mean(mu)  # subtract mean across markers
      torch_exp(Zc) #gives geometric mean = 1 (consistent with prior)
      #exp_mu <- torch_exp(mu)
      #exp_mu / torch_mean(exp_mu)
    }
    
    if (step %% stepBatch == 0) {
      #A_map_maxdiff = max(abs(as.numeric(A_map - A_map_prev)))
      diff <- abs(as.numeric(log(A_map + 1e-12) - log(A_map_prev + 1e-12)))
      diff[!is.finite(diff)] <- Inf #avoid crashing
      A_map_maxdiff <- max(diff)
      Ahat = as.numeric(A_map) #update estimated MAE (based on map)
      if(verbose) {
        cat("Step:", step, 
            "ELBO:", elbo$item(), 
            "omega:", round(as.numeric(omega),2), 
            "MAE-maxChanged: ",signif(A_map_maxdiff,3),
            "tau:", tau$item(), "\n")
      }
      A_map_prev = A_map #update previous estimate
      if(A_map_maxdiff < stopTol) break; #Stop iterations if no difference in MAE
    }
  }
  MAE_est = setNames(Ahat,markers) #this is the estimate
  return(MAE_est)
}
