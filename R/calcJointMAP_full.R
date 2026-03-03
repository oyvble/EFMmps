#' @title calcJointMAP_full
#' @author Oyvind Bleka
#' @description Joint optimization of theta and MAE along with a penalty for MAE
#' @param NOC Number of contributors in model.
#' @param samples A list of samples (evidence) with structure [[samplename]][[locus]] = list(adata,...)
#' @param popFreq A list of allele frequencies for a given population.
#' @param refData Reference objects has locus-list element with a list element 'r' which contains a 2 long vector with alleles for each references.
#' @param condOrder Specify conditioning references from refData (must be consistent order). For instance condOrder=(0,2,1,0) means that we restrict the model such that Ref2 and Ref3 are respectively conditioned as 2. contributor and 1. contributor in the model. 
#' @param knownRef Specify known non-contributing references from refData (index). For instance knownRef=(1,2) means that reference 1 and 2 is known non-contributor in the hypothesis. This affectes coancestry correction.
#' @param kit shortname of kit: Obtained from getKit()
#' @param DEG Boolean of whether Degradation model should be used
#' @param BWS Boolean of whether back-stutter model should be used
#' @param FWS Boolean of whether for-stutter model should be used
#' @param AT The analytical threshold given. Used when considering probability of allele drop-outs.
#' @param pC A numeric for allele drop-in probability. Default is 0.
#' @param lambda Parameter in modeled peak height shifted exponential model. Default is 0.
#' @param fst is the coancestry coeffecient. Default is 0
#' @param dynThresh Possible to specify a dynamic threshold (also called fractional)
#' @param steptol Argument used in the nlm function for faster return from the optimization (tradeoff is lower accuracy).
#' @param hyppar_tau Hyperparameters for tau Prior (inv-gamma)
#' @param hyppar_sigma Hyperparameters of sigma (must be 3 elements long: min, max and sd)
#' @param verbose Whether to print progress of optimization

#Function that performs a joint optimization of theta and MAE along with a penaalty for MAE
#UTILIZING THE FULL LIKELIHOOD FUNCTION (utilizing calcMLEforMAE to optimize on MAE)
#3-step block coordinate:
#Step 1: Update theta given MAE and tau,
#Step 2: Update MAE given theta and tau,
#Step 3: Update tau given MAE (independent of theta)
#refData=NULL;condOrder=NULL;knownRef=NULL
#hyppar_tau=c(2,1);hyppar_sigma=c(0,0.5,1);steptol=1e-4
calcJointMAP_full = function(NOC,samples,popFreq,refData=NULL,condOrder=NULL,knownRef=NULL, kit=NULL, DEG=TRUE, BWS=FALSE, FWS=FALSE, AT=10,pC=0.05,lambda=0.01,fst=0,dynThresh=0, steptol=1e-4, hyppar_tau=c(2,1),hyppar_sigma=c(0,0.5,1), verbose=FALSE) {
  maxIt = 1000 #max number of outer loop iterations
  BWS_sample = BWS #INDICATE WHETHER BW STUTTER MODEL SHOULD BE APPLIED OR NOT
  FWS_sample = FWS #INDICATE WHETHER BW STUTTER MODEL SHOULD BE APPLIED OR NOT
  alphaDamping <- 0.5  # 1 means damping turned off (not recomended)

  #Prior step: Init values for MAE and tau (and prior of tau):
  MAEhat = estimateMAE(samples, kit=kit, useEmpirical=TRUE,imputeDropout=AT/2)#, verbose=FALSE, showPlot=FALSE,
  tauMax <- tauhat <- sd(log(MAEhat)) #note that tau is the standard deviation, not the variance
  #curve(extraDistr::dinvgamma(x,hyppar_tau[1],hyppar_tau[2]),from=0,to=10);abline(v=tauhat^2)
  #curve(dgamma(x,hyppar_tau[1],hyppar_tau[2]),from=0,to=10);abline(v=tauhat^2)
  
  #INIT MODEL FIT (DECIDE IF STUTTER MODELS SHOULD BE APPLIED)    
  #MAEhat = MAEhat*0 + 1 #assume flat
  mle_givenMAE = calcMLE(NOC,samples,popFreq,refData,condOrder, knownRef, kit, DEG, BWS_sample, FWS_sample, AT,pC,lambda,fst,dynThresh=dynThresh,MAEmarker=MAEhat)
  thetahat = mle_givenMAE$fit$thetahat2
  if(BWS_sample) { #turn off stutter model if not useful
    BWstutt = thetahat[grepl("BWstutt",names(thetahat))] 
    if(BWstutt<1e-4) BWS_sample = FALSE #no stutter signal obtained)
  }
  if(FWS_sample) { #turn off stutter model if not useful
    FWstutt = thetahat[grepl("FWstutt",names(thetahat))] 
    if(FWstutt<1e-4) FWS_sample = FALSE #no stutter signal obtained)
  }
  
  #PROVIDING 2-step approach
  if(verbose) cat(paste0("Init theta: ",paste0(round(mle_givenMAE$fit$thetahat2,2),collapse="/")),"\n")
  if(verbose) cat(paste0("Init  tau: ",paste0(round(tauhat,2),collapse="/")),"\n")
  
  #1) Obtain start values:
  MAEhat0 <- MAEhat_before <- MAEhat #store prevous value
  M = length(MAEhat) #number of markers
  #MAEhat = MAEhat*0 + 1 #start with 1
  Cobj = NULL
  for(it in 1:maxIt) {
  #  it=1
    #Step 1: Optimize theta     
#    MAEmarker=MAEhat  
    mle_givenMAE = calcMLE(NOC,samples,popFreq,NULL,NULL, NULL,kit, DEG, BWS_sample, FALSE, AT,pC,lambda,fst,dynThresh=dynThresh,MAEmarker=MAEhat,steptol = steptol, hyppar_sigma=hyppar_sigma,resttol = 0)
    if(any(is.na(mle_givenMAE$fit$thetahat2))) stop("No valid params")
    
    #Step 2: Optimize MAE
    mleMAE = calcMLEforMAE(mlefit=mle_givenMAE, MAEmarkerInit = MAEhat, tau= tauhat, steptol = steptol)
    #mleMAE$foo
    #mleMAE2 = calcMLEforMAE(mlefit=mle_givenMAE,MAEmarkerInit = MAEhat*0 + 1,tau= 0.7639469)
    
    #Include damping on MAE:
    b_old <- log(MAEhat) #mean(b_old)
    b_new <- log(mleMAE$MAE) #mean(b_new)
    b_mix <- (1-alphaDamping)*b_old + alphaDamping*b_new
    MAEhat <- exp(b_mix - mean(b_mix)) #this is updated MAE (dampened)
    #MAEhat <- MAEhat / mean(MAEhat) #this is old aritmetic mean = 1 restriction
    bcur <- log(MAEhat) #transfer to log-scale
    
    #Step 3: Optimize tau (assume half-normal)
    #max(abs(A_to_z(MAEhat)-bhat))
    SS <- sum(bcur^2) #get sum square
    #tau2 <- (hyppar_tau^2/2)*( sqrt(M^2 + (4*SS)/(hyppar_tau^2)) - M) #Update assuming Half-normal
    tau2 <- (hyppar_tau[2] + 0.5*SS) / (hyppar_tau[1] + M/2 + 1) #update assuming inv-gamma
    tauhat <- sqrt(max(tau2, 1e-16)) #obtain updated tau estimate
    
    #Calculate the total likelihood (end of each steps)
    c = mle_givenMAE$prepareC
    if(is.null(Cobj)) Cobj = prepareCobj(c, SNPmodule=FALSE) #use wrapper function to obtain C++ pointer
    ll <- Cobj$calcGenoWeightsMax(as.numeric(c(mleMAE$paramsBefore, MAEhat[c$markerNames], mleMAE$paramsAfter)))
    lp_MAE = sum(dnorm(log(MAEhat),0,tauhat,log = TRUE)) #get prior term
    #lp_tau <- extraDistr::dhnorm(tauhat, hyppar_tau, log=TRUE)   #tauhat^2/(2*hyppar_tau^2) #get prior term
    #lp_tau <- extraDistr::dinvgamma(tauhat^2,alpha = hyppar_tau[1],beta=hyppar_tau[2],log=TRUE) #include prior on tau
    lp_tau <- dgamma(1/(tauhat^2),shape = hyppar_tau[1],rate = hyppar_tau[2],log=TRUE) - 2*log(tauhat^2) #include prior on tau
    obj_fun = ll + lp_MAE + lp_tau
    
    maxDiff <- max(abs(log(MAEhat) - log(MAEhat_before)))
    if(maxDiff<1e-3) {
      break
    } else {
      MAEhat_before = MAEhat
      if(verbose) {
        cat(paste0("\n----------------------------\n"),
        paste0("After iteration: ",it,"\n"),paste0("maxDiff: ",paste0(round(maxDiff,4),collapse="/"),
        paste0("  Obj-fun: ",round(obj_fun,5),"\n"),
       # paste0("  ll: ",round(ll,5),"\n"),
        paste0("theta: ",paste0(round(mle_givenMAE$fit$thetahat2,2),collapse="/")),
        paste0("  tau: ",paste0(round(tauhat,2),collapse="/"))))
       # plot(MAEhat0[names(MAEhat)],MAEhat);abline(a=0,b=1)
      }
    }
  } #end for each iter
  Cobj$close() #free memory
  convergedModel = mle_givenMAE #store fitted mle object
  convergedModel$objfun = obj_fun #store object function that is optimized
  convergedModel$tau = tauhat
  convergedModel$niter = it
  convergedModel$hyppar_sigma = hyppar_sigma
  return(convergedModel)
} 
