#' @title estimateMAE2
#' @author Oyvind Bleka
#' @description Estimates Marker Amplification efficiency (MAE) using whole profile
#' @details Estimating MAE using Variational inference (VI) where ELBO is optimized using torch
#' @param NOC Number of contributors in model.
#' @param samples A list of samples (evidence) with structure [[samplename]][[locus]] = list(adata,...)
#' @param popFreq A list of population frequency data [[samplename]][[locus]] = list(adata,...)
#' @param kit shortname of kit: Obtained from getKit(). Used to correct for degradation
#' @param DEG Boolean of whether Degradation model should be used
#' @param BWS Boolean of whether back-stutter model should be used
#' @param FWS Boolean of whether for-stutter model should be used
#' @param AT The analytical threshold given. Used when considering probability of allele drop-outs.
#' @param pC A numeric for allele drop-in probability. Default is 0.
#' @param lambda Parameter in modeled peak height shifted exponential model. Default is 0.
#' @param fst is the coancestry coeffecient. Default is 0.
#' @param dynThresh Possible to specify a dynamic threshold (also called fractional)
#' @param useEmpirical Whether to return simple empirical estimates
#' @param imputeDropout optional value to impute empty markers
#' @param omega_max Maximum allowed value of omega (PH.variability): Hyperparameter of omega prior.
#' @param options Options to use in the VI iterations (list)
#' @param verbose Whether to print progress of optimization
#' @param seed set seed for reproducibility
#' @param grpsymbol separator for repeatunit and LUS
#' @param MAEshrink Shrinkage value to the empirical method (pre-fit)
#' @param MAEshrink2 Shrinkage value to the empirical method (post-fit)
#' @return Estimated MAE (based on MAP or posterior mean based on MC)
#' @export 



#samples=samplesUse;useEmpirical = TRUE
#showPlot=T;useMAP=T; useTorch=T; verbose=T;
#options = MAEoptions
#DEG = FALSE; BWS = FALSE; FWS = FALSE;kit=NULL
#DEG = TRUE; BWS = TRUE; FWS = FALSE;grpsymbol="_"
estimateMAE2 = function(NOC,samples, popFreq=NULL, kit=NULL, DEG = FALSE, BWS = FALSE, FWS = FALSE, 
                        AT=10, pC=0.05,lambda=0.01, fst=0, dynThresh=0,
                        useEmpirical=FALSE,imputeDropout=NULL,omega_max=0.5,
                        options = list(num_samples=1e4,maxIter=1000,stepBatch=50, stopTol=0.001),
                        verbose=FALSE, seed=NULL, grpsymbol="_", MAEshrink=0,MAEshrink2=0) {
  if(!is.null(seed)) set.seed(seed)
  if(is.null(popFreq)) stop("Not implemented... (equal frequencies would be natural here)")
   
  #Step 1) Obtain "Perfect fit" naive method
  #MAE_naive
  MAE_naive = estimateMAE(samples,kit=kit,imputeDropout=imputeDropout,useEmpirical=TRUE,MAEshrink=MAEshrink)

  #Step 2) Estimate model under Hd assuming NOC
  fit_naive = calcMLE(NOC,samples,popFreq,kit=kit,DEG = DEG, BWS = BWS, FWS = FWS, AT=AT, pC=pC, lambda=lambda,dynThresh=dynThresh, fst=fst, MAEmarker = MAE_naive)
#plotTopMPS2(fit_naive)  
  #Obtain estimated Mx
  thetahat2 = fit_naive$fit$thetahat2
  Mxhat = thetahat2[1:NOC] #obtain Mx hat 
  
  #Step 3) Perform DC to obtain most likely profile
  dc = deconvolve(fit_naive)
  #topRanked = dc$toprankGi
  
  #Obtain expected Peak heights:
  withStutterModel = BWS || FWS
  df = .getDataToPlotProfile(fit_naive,dc,kit=kit,withStutterModel=withStutterModel,grpsymbol=grpsymbol,useFlatMAE=TRUE)
  #NOTE: BE SURE TO USE FLAT MAE (otherwise it is poor fit)
#  df = EFMmps:::.getDataToPlotProfile(fit_naive,dc,kit=kit,withStutterModel=withStutterModel,grpsymbol=grpsymbol)

  #Step 4) Use top rank together with Mxhat to create a expectation vector
  locNames = fit_naive$prepareC$markerNames
  nA = fit_naive$prepareC$nAlleles #number of alleles
  nR = fit_naive$prepareC$nRepMarkers #number of replicates per marker
  Yvec = fit_naive$prepareC$peaks  #register peak heights
  Evec = rep(0,length(Yvec)) #construct expectation (Across all replicates)
  YmList = list() #store as list in addition
  for(l in seq_along(locNames)) {
#      l=1
    loc = locNames[l]
    startIndMarker = fit_naive$prepareC$startIndMarker_nAlleles[l] #number of underlying alleles
    startIndMarkerReps = fit_naive$prepareC$startIndMarker_nAllelesReps[l] #number of observed alleles (includes replicates)
    allele_rng = startIndMarker + seq_len(nA[l])
    allele_rngReps = startIndMarkerReps + seq_len(nA[l]*nR[l])
    allelesMarker = fit_naive$prepareC$alleleNames[allele_rng]
#    topG = strsplit(topRanked[[loc]][1,],  "/") #get top ranked
    
    df_marker = df[df$Marker==loc,,drop=FALSE]
    df_marker = df_marker[!duplicated(df_marker$Allele),,drop=FALSE]
    indDF = match(allelesMarker,df_marker$Allele)
    df_marker = df_marker[indDF,,drop=FALSE]
    contrVec = sapply(strsplit(df_marker$EXP,"/"),function(x) as.numeric(x[length(x)]))
    contrVec[is.na(contrVec)] = 0 #insert as zero if missing (i.e. not considered)
    Ymarker = Yvec[allele_rngReps] #include across replicats
    Ymarker[Ymarker==0] = imputeDropout #impute small value for those missing
    useIdx = which(contrVec>1) #only consider alleles with contribution (require at least 1)
    #NOTE: REQUIRING ONLY >0 may give bias towards the "99" alleles which we dont want
    
    YmList[[loc]] = numeric()
    for(idx in useIdx) {
    #  idx=5
      yRange_Allele = (idx-1)*nR[l] + 1:nR[l] #get range of selected allele (idx)
      YmList[[loc]] = c(YmList[[loc]], log(Ymarker[yRange_Allele]) - log(contrVec[idx])) #insert contribution
      
      Evec[startIndMarkerReps + yRange_Allele] = contrVec[idx] #insert contribution
    }
  }
 # sum(sapply(YmList,length))
  
  #ESTIMATE USING RANDOM EFFECT MODEL (REML)
  MAE_eblup_logged = .getREML_GroupEffects(YmList)
  MAE_eblup_logged = MAE_eblup_logged - mean(MAE_eblup_logged) #ensure mean(logMAE)==0
  MAE_eblup_loggedShrinked = MAE_eblup_logged/(1+MAEshrink2) #provide shrinkage  (from v1.2.1)
  MAE_eblup <- setNames(exp(MAE_eblup_loggedShrinked), names(YmList)) #Note: this is geometric mean = 1 restriction 
  
  #MAE_eblup = setNames( exp(MAE_eblup_unlogged),names(YmList) ) #take exponential
  #MAE_eblup2 = MAE_eblup/mean(MAE_eblup) #this is aritmetic mean = 1 restriction 
#var(MAE_eblup2)
  if(useEmpirical) return(MAE_eblup)

  ##############################  
  #CONTINUE WITH ELBO ALGORITHM#
  ##############################  
  
  muhat = thetahat2[NOC+1] #obtain a good estimate of mu
  #omega_min = 0 #thetahat2[NOC+2] #this would be a lower limit of omega
  #Note from v1.2 we apply zero as minimum, similar as for estimateMAE
  
  #Make subset of alleles to use in VI algorithm
  useInd = Evec>0 #only consider alleles with contribution
  EvecUse = Evec[useInd]/muhat #remember to re-scale to obtain the shape param
  YvecUse = Yvec[useInd]
  YvecUse[YvecUse==0] = imputeDropout #impute small value for those missing
#  plot(EvecUse,YvecUse)
#  length(EvecUse)==length(YvecUse)
#  sum(useInd)==sum(sapply(YmList,length))
  #Prefit model parameters before reunning VI:
  sumY = .estimateMAE_helper(samples, kit=kit, imputeDropout=imputeDropout) 
#  sumY = EFMmps:::.estimateMAE_helper(samples, kit=kit, imputeDropout=imputeDropout) 
  theta0 = fitgammamodel(sumY)
  mu0 = muhat #theta0[1] #assume known (already good guess)
  #omega_max = theta0[2] #this is used as maximum of omega (part of ELBO)
  nMarkers <- length(sumY)

  #Mapping allele indices to be used for each MAE param
  mapVec = unlist(lapply(seq_along(YmList), function(i) rep(i,length(YmList[[i]]))))
#  length(mapVec)
  #PERFORM ELBO USING TORCH
  require(torch)
  num_samples = options$num_samples
  maxIter = options$maxIter
  stepBatch = options$stepBatch
  stopTol = options$stopTol
  mu0_torch = torch::torch_tensor(mu0)
  #omega_range_torch = torch_tensor(omega_max - omega_min) #not used anymore
  omega_max_torch = torch::torch_tensor(omega_max)
  y_torch = torch::torch_tensor(YvecUse)
  logy_torch = torch::torch_log(y_torch)
  c_torch = torch::torch_tensor(EvecUse) #this is contribution expectation
  mapVec_torch <- torch::torch_tensor(mapVec , dtype = torch_long())  # subtract 1 for 0-based indexing
  
  #  num_samples=1e4
  # Initialize variational parameters (requires_grad = TRUE for optimization)
  mu <- torch::torch_zeros(nMarkers, requires_grad = TRUE)
  #mu = torch_tensor(log(MAE_naive[locNames]),requires_grad = TRUE)
  log_sigma <- torch::torch_zeros(nMarkers, requires_grad = TRUE)
  
  # Initialize model parameters
  w <- torch::torch_tensor(0.0, requires_grad = TRUE)  # Unbounded parameter for omega
  log_tau <- torch::torch_tensor(0.0, requires_grad = TRUE)    # log(tau) for positivity
  
  # Define optimizer (all parameters together)
  optim <- torch::optim_adam(params = list(mu, log_sigma, w, log_tau), lr = 0.01)
  
  # Placeholder for actual log-likelihood function: log p(data | theta, A)
  torch_logPIconst = torch_log(2 * pi) #used several places
  
  # Training loop
  A_map_prev = mu
  for (step in seq_len(maxIter)) {
  #  step=1
    optim$zero_grad()
    
    sigma <- torch::torch_exp(log_sigma)
    tau <- torch::torch_exp(log_tau)
    omega <- omega_max_torch * torch_sigmoid(w)  # ω in (0, ω_max)
    scale <- mu0_torch * omega^2
    
    #Perform sampling first: REPARAMETERIZING OF MAE (RESTRICTION TRICK)
    epsilon <- torch::torch_randn(c(num_samples, nMarkers))
    Z <- mu$unsqueeze(1) + sigma$unsqueeze(1) * epsilon
    
    Zc <- Z - torch::torch_mean(Z, dim = 2, keepdim = TRUE)  # subtract mean across markers
    A  <- torch::torch_exp(Zc) #gives geometric mean = 1 (consistent with prior)
    #expZ <- torch_exp(Z) #aritmetic mean code
    #A <- expZ / torch_mean(expZ, dim = 2, keepdim = TRUE)  #aritmetic mean code
    
    #I) Compute log p(data | theta, A): DATA LIKELIHOOD
    A_expanded <- A$index_select(2, mapVec_torch) #expanding A
    shape <- A_expanded * c_torch  / (omega^2) #obtain shape for model (vary with allele and sample)
    log_p_data <- (shape - 1) * logy_torch - y_torch / scale - torch_lgamma(shape) - shape * torch_log(scale)
    
    log_p_data_sum <- torch::torch_sum(log_p_data, dim = 2)  # dim=[num_samples]
    
    #II) PRIOR log p(Z | 0, tau): (PRIOR FOR MAE)
    log_pZ <- -0.5 * torch::torch_sum( torch_logPIconst + torch_log(tau) + (Z^2) / tau, dim = 2 )  # dim=[num_samples]
    
    #III) Posterior log q(Z | mu, sigma): APPROXIMATION OF POSTERIOR OF MAE (mean-field)
    log_qZ <- -0.5 * torch::torch_sum( torch_logPIconst + 2 * log_sigma$unsqueeze(1) + 
                                  ((Z - mu$unsqueeze(1))^2) / sigma$unsqueeze(1)^2, dim = 2)  # dim=[num_samples]
    
    #IV) Prior on w (Normal(0, 1)): PRIOR OF w (not same as omega)
    log_p_w <- -0.5 * (w^2 + torch_logPIconst) #dim=1 (constant)
    
    elbo_samples <- log_p_data_sum + log_pZ - log_qZ  # [S]
    elbo <- torch::torch_mean(elbo_samples) + log_p_w
    
    loss <- -elbo  # Maximize ELBO = minimize -ELBO
    loss$backward()
    optim$step()
    
    #MAP estimates:
    A_map <- {
      Zc <- mu - torch::torch_mean(mu)  # subtract mean across markers
      torch::torch_exp(Zc) #gives geometric mean = 1 (consistent with prior)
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
  } #end for each steps
  MAE_est = setNames(Ahat,locNames) #this is the estimate
  return(MAE_est)
}
