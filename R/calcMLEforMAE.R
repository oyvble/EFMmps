#' @title calcMLEforMAE
#' @author Oyvind Bleka
#' @description FUNCTION FOR OPTIMIZING (MLE) MAE PARAMS GIVEN theta-parameters
#' UTILIZING THE FULL LIKELIHOOD FUNCTION (PART OF calcJointMAP_full)
#' @param mlefit returned object from calcMLE
#' @param MAEmarkerInit Start values for MAE
#' @param tau Parameter of the MAE prior (standard devation)
#' @param SNPmodule Whether SNP module should be applied (dynThresh/parallelization differs)
#' @param steptol Argument used in the nlm function for faster return from the optimization (tradeoff is lower accuracy).
#' @param verbose Whether to print progress of optimization

#FWS=TRUE;fst=0.01;knownRel=NULL;ibd=NULL;minF=NULL;normalize=TRUE;steptol = 1e-4;nDone=3;verbose=TRUE;priorBWS=NULL;priorFWS=NULL;maxThreads=0;adjQbp = FALSE;resttol=1e-6;SNPmodule = FALSE
#dynThresh=0; 

#MAEmarkerInit=NULL;tau=NULL;SNPmodule=FALSE;verbose=FALSE
calcMLEforMAE = function(mlefit,MAEmarkerInit=NULL,tau=NULL,SNPmodule=FALSE,steptol=1e-4,verbose=FALSE) {
  start_time <- Sys.time() #start timer
  
  #helpfunctions: transform between z (logMAE) and MAE
  A_to_z = function(Avec) {
    #log(Avec / mean(Avec)) #old transform (mean(MAE)=1)
    b <- log(pmax(Avec, 1e-300)) #ensure as numerical stable
    return(b - mean(b))     # ensures mean(z)=0
  }
  z_to_A = function(zvec) {
    #eb <- exp(zvec - max(zvec))
    #eb / mean(eb)
    return(exp(zvec - mean(zvec)))
  }
  
  #get startvalues
  if(is.null(MAEmarkerInit)) MAEmarkerInit = mlefit$model$MAEmarker
  if(is.null(tau)) tau = sd(log(MAEmarkerInit)) #defined as standard deviation
  
  #Prepare object for calling likelihood funciton
  c = mlefit$prepareC
  obj = prepareCobj(c, verbose, SNPmodule) #use wrapper function to obtain C++ pointer

  #Prepare fixed parameters (Theta)
  paramsFitted = mlefit$fit$thetahat2 #obtain parameters to condition on
  params0 = paramsFitted[1: (mlefit$model$nC+2)]  #obtain core parameters (always applied)
  DEGparam = ifelse(mlefit$modelType[1],paramsFitted[mlefit$model$nC+3],1) #get deg param
  BWparam = ifelse(mlefit$modelType[2],paramsFitted[mlefit$model$nC+3+sum(mlefit$modelType[1])],0) #get bw stutt param
  FWparam = ifelse(mlefit$modelType[3],paramsFitted[mlefit$model$nC+3+sum(mlefit$modelType[1:2])],0) #get bw stutt param
  paramsBefore = c(params0,DEGparam)  #params before MAE
  paramsAfter = c(BWparam,FWparam) #params after MAE
  
  #Likelihood function to optimize
#  zvec = A_to_z(MAEmarkerInit)
  negloglikMAE = function(zvec) {
    MAEvec = z_to_A(zvec)
    MAEvec <- MAEvec / mean(MAEvec)
    MAEvec <- pmax(MAEvec, 1e-12)
    #mean(MAEvec)
    paramsExtended = c(paramsBefore,MAEvec,paramsAfter)
    loglik = obj$calcGenoWeightsMax(as.numeric(paramsExtended)) #evaluate likelihood (Exact)
    logPrior = sum(dnorm(log(MAEvec),0,tau,log = TRUE)) #get prior term
    lp = loglik + logPrior #get posterior weight
    return(-lp)
  }  
    
  zvec0 = A_to_z(MAEmarkerInit)   #obtain start value
  suppressWarnings({
    foo = nlm(f=negloglikMAE, p=zvec0,hessian=FALSE,iterlim=1000,steptol=steptol)#,print.level=2)
  })
  obj$close() #free memory
  
  MAEhat = z_to_A(foo$estimate)
  names(MAEhat) = c$markerNames
  #plot(MAEmarkerInit,MAEhat);abline(a=0,b=1)
  
  #CLOSE after storing time
  time = ceiling(as.numeric(Sys.time() - start_time, units="secs")) #obtain time usage in seconds
   #.secondToTimeformat(time)
  return(list(foo=foo,MAE=MAEhat,time=time,MAEmarkerInit=MAEmarkerInit,tau=tau,SNPmodule=SNPmodule,steptol=steptol,
              paramsBefore=paramsBefore,paramsAfter=paramsAfter))
}