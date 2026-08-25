
#nC=NOC;refData=NULL; condOrder=NULL; knownRef=NULL; knownRel=NULL;ibd=NULL;minF=NULL;normalize=TRUE;adjQbp=FALSE;dynThresh=0;SNPmodule=FALSE;maxThreads=0;priorBWS=NULL; priorFWS=NULL;resttol=0;nDone=3
calcMLE = function(nC,samples,popFreq, refData=NULL, condOrder = NULL, knownRef = NULL, kit=NULL,DEG=FALSE,BWS=FALSE,FWS=FALSE,
  AT=50,pC=0.05,lambda=0.01,fst=0,knownRel=NULL,ibd=NULL,minF=NULL,normalize=TRUE,steptol = 1e-4,nDone=3,verbose=FALSE,
  priorBWS=NULL,priorFWS=NULL, maxThreads=0, adjQbp = FALSE, resttol=1e-6,
  dynThresh=0, useDynMax=TRUE, MAEmarker=NULL, SNPmodule = FALSE, hyppar_sigma=NULL) {

  if(!is.null(hyppar_sigma) && length(hyppar_sigma)!=3) stop("hyppar_sigma must be exact length=3")
  start_time <- Sys.time()

  #Preparing variables to fill into C++ structure
  if(SNPmodule) {
    c = prepareC_SNP(nC,samples,popFreq, refData, condOrder, knownRef,AT,pC,lambda,fst,knownRel,ibd,dynThresh)
  } else {
    c = prepareC(nC,samples,popFreq, refData, condOrder, knownRef, kit,BWS,FWS,AT,pC,lambda,fst,knownRel,ibd,minF,normalize, adjQbp, dynThresh,useDynMax)
  }
  c$SNPmodule = SNPmodule
  if(DEG && !c$useDEG) {
    print("Degradation had to be turned off since kitinfo was not found for selected kit.")
    DEG = FALSE
  }
  modTypes = setNames(c(DEG,BWS,FWS),c("DEG","BWS","FWS")) #obtain model types
  c$modTypes = modTypes #also store in c object
  c$maxThreads = as.integer(maxThreads) #stored only here
  c$nU = nC-sum(condOrder>0)  #obtain number of unknowns (also stored in c++ object)

 # plot(meanbp,sumY)
   
  #obtain expected startpoints of (PHexp,PHvar,DegSlope)
  thetaPresearch = fitStartValues(c,DEG)
  thetaPresearch[2] = max(thetaPresearch[2],0.2) #use minimum 0.2 in PHvar in presearch
  if(!DEG) thetaPresearch = c(thetaPresearch,1)

  if(is.null(MAEmarker)) {
    MAEmarker = rep(1,c$nMarkers)
  } else {
    MAEmarker = MAEmarker[c$markerNames]
  }
  thetaPresearch = c(thetaPresearch,MAEmarker) #adding markers
  
  #PREPARE FEEDING DATA INTO C++ structure
  if(verbose) print("Carrying out preparations for optimizing...")
  obj = prepareCobj(c, verbose, SNPmodule) #use wrapper function to obtain C++ pointer
 
#  nTotEvals = (c$nAlleles+c$nPotStutters)*(c$nAlleles*(c$nAlleles+1)/2)^c$nC #number of evaluations

#################################################################################################    
#The program will now perform a pre-search of likely paramters and store the highest obtained genotype likelihoods
#The idea is to restrict the genotype outcome to only use the most important ones (a tolerance is used to define this)

  restTime=system.time({ #prepare restriction (can take a while)
    preSearched = .preSearch(obj,c,thetaPresearch,resttol,priorBWS, priorFWS)
  })[3]
  if(verbose) print(paste0("Presearch done and took ",round(restTime),"s. Start optimizing..."))
  presearchFitList = preSearched$presearchFitList
  restprop = preSearched$restprop
  nEvals = sum(sapply(presearchFitList,function(x) nrow(x))) #store number of evaluations used
  if(verbose) print(paste0("Percentage of genotype outcome to be used: ",round(restprop*100,1),"% (threshold=",resttol,")"))
  
 #END NEW#############################################################################    
  
  #function for calling on C-function: Must convert "real domain" values back to model params 
#  phi=phi0
  negloglikYphi = function(phi,progressbar=TRUE) { #assumed order: mixprop(1:C-1),mu,sigma,beta,xi
    param = .convBack(phi,nC, modTypes) #must be full parameter vector
    twoLastInds = -1:0 + length(param)
    paramStutters = param[twoLastInds]  #obtain stutter params (always last two)
    paramExtended = c(param[-twoLastInds],MAEmarker,paramStutters)
    
    loglik = obj$loglik(as.numeric(paramExtended) ) 
    if(any(paramStutters>=1)) return(Inf) #dont allow above 1
    if(!is.null(priorBWS) && paramStutters[1]>0) loglik = loglik + log( priorBWS(paramStutters[1]) )
    if(!is.null(priorFWS) && paramStutters[2]>0) loglik = loglik + log( priorFWS(paramStutters[2]) )
    if(!is.null(hyppar_sigma)) {
      sigma = param[nC+2] #obtain CV
      if (sigma <= hyppar_sigma[1] || sigma >= hyppar_sigma[2]) {
        loglik = -Inf
      } else {
        sigma_range = hyppar_sigma[2] - hyppar_sigma[1] #get outcome range of sigma
        sigma_trans = (sigma - hyppar_sigma[1]) / sigma_range #transfor to be between [0,1]
        sigma_trans <- pmin(pmax(sigma_trans, 1e-12), 1 - 1e-12) #avoid boundaries
        # log-Jacobian: log |d qlogis(sigma) / d sigma| = -log(range) - log(p) - log(1-p)
        logjacob =  -log(sigma_range) - log(sigma_trans) - log(1 - sigma_trans) #this is jacobian of transform
        lp_sigma = dnorm(qlogis(sigma_trans),mean=0,sd=hyppar_sigma[3],log=TRUE) + logjacob #obtain log prior distibution
        loglik = loglik + lp_sigma #add prior of sigma to the likelihood
      }
    }
    if(progressbar) {
      progcount <<- progcount + 1 #update counter
      if(verbose) setTxtProgressBar(progbar,progcount)  #only show progressbar if verbose(and if decided to show)
    }
    #print(loglik)
    return(-loglik) #weight with prior of stutter.
  }  
  
  #Narrow down candidate searches after preSearch
  #Obtain %-wise best solutions in pre-search (per stutter types)
  truncatePercentageLevel = 0.01 #keep all with at least 1%
  #  table =  presearchFitList[[1]]
  bestPreSearchParamsList = lapply(presearchFitList, function(table) {
    maxLikInds = 1
    if(nrow(table)>1) {
      loglik0vec = table[,ncol(table)]
      lik0vec = exp(loglik0vec-max(loglik0vec)) #avoid overflow by subtract max
      lik0vec = lik0vec/sum(lik0vec)
      maxLikInds = which(lik0vec>truncatePercentageLevel) #all with more than 1% likelihood
    }
    #barplot(lik0vec)
    return(table[maxLikInds,,drop=FALSE])#,-ncol(table)])
  })
  
  #Arrange all search sets into one matrix and remove duplicated Mx-sets:
  #The top "nDone" sets will be kept (zero-stutter values are lowest on list unless they provide unique Mx sets)
  bestPreSearchParams = do.call("rbind",bestPreSearchParamsList)
  isDup = duplicated(bestPreSearchParams[,1:nC,drop=FALSE])
  bestPreSearchParams = bestPreSearchParams[!isDup,,drop=FALSE]
  if(nrow(bestPreSearchParams)>1) {
    ord = order(bestPreSearchParams[,ncol(bestPreSearchParams)],decreasing=TRUE)
    nbestUse = max(1,min(nDone,length(ord))) #here nDone is used to steer maximal number of optimizations
    bestPreSearchParams = bestPreSearchParams[ord[1:nbestUse],,drop=FALSE]
  }
  
  #Evaluate one time to get timer:
  np = (nC+1) + DEG + BWS + FWS  #obtain number of parameters
  maxIterProgress = (np-2)*100 #maximum iterations in progressbar
  logLiks = bestPreSearchParams[,ncol(bestPreSearchParams)]
  maxIdx = which.max(logLiks)
  maxL <- logLiks[maxIdx] #extract maximum obtained
  thetaFull = bestPreSearchParams[maxIdx,-ncol(bestPreSearchParams)] #remove last elem
  thetaStart = .getThetaUnknowns(thetaFull,nC,modTypes) #obtain start value of theta
  phi0 = .getPhi(thetaStart,nC,modTypes) #Note:Remove restrictive
  timeOneCall = system.time({ #estimate the time for calling the likelihood function one time 
    negLikVal <- negloglikYphi(phi=phi0,FALSE)   #check if start value was accepted
  })[3] #obtain time in seconds
  if(is.null(hyppar_sigma)) { #must be special handled since bestPreSearch not accounting for prior 
    if(length(maxL)==0) maxL = -Inf #insert in case of none found
    valdiff = abs(negLikVal+maxL) #get loglik diff
    isInaccurate = !is.nan(valdiff) && !is.na(valdiff) && valdiff>0.01
    if(verbose && isInaccurate) print("WARNING: The performed restriction may give inaccurate likelihood values. You should reduce the restriction threshold.")
  }
  
  #Show upper expected time:
  expectedTimeProgress0 = timeOneCall*maxIterProgress
  expectedTimeProgress = .secondToTimeformat(expectedTimeProgress0)
  showProgressBar = expectedTimeProgress0 > 10 #show if more than 10s
  if(verbose && showProgressBar) print(paste0("Expected (upper) time per optimization is ", expectedTimeProgress, " (HH:MM:SS):")) 
  
  #TRAVERSE
  maxPhi <- rep(NA,np) #Set as NULL to recognize if able to be estimated
  maxL = -Inf #init likelihood as zero (important for storing results)
  for(startParamIdx in seq_len(nrow(bestPreSearchParams)))  {
#    startParamIdx=1
    thetaFull = bestPreSearchParams[startParamIdx,-ncol(bestPreSearchParams)] #remove last elem
    thetaStart = .getThetaUnknowns(thetaFull,nC,modTypes) #obtain params to use
    if(!is.null(hyppar_sigma)) thetaStart[nC+1] = sum(hyppar_sigma[1:2])/2#runif(1,hyppar_sigma[1],hyppar_sigma[2]) #use random start point if given
    
    if(verbose) {
      print(paste0("Performing optimization ",startParamIdx,"/",nrow(bestPreSearchParams),"...."))
      #print(paste0("Start value used: ",paste0(round(thetaStart,2),collapse="/")))
    }

    #PREPARE PROGRESSBAR
    progcount  = 1 #progress counter for optimization (reset for each sucessful optimization)
    if(verbose && showProgressBar) {
      progbar <- txtProgressBar(min = 0, max = maxIterProgress, style = 3) #create progress bar)
    }

    #PERFORM OPTIMIZATION
    phi0 = .getPhi(thetaStart,nC,modTypes)
    tryCatch( { #This step may fail due to singularity
      suppressWarnings({
        foo = nlm(f=negloglikYphi, p=phi0,hessian=FALSE,iterlim=1000,steptol=steptol, progressbar=showProgressBar)#,print.level=2)
      })
      if(verbose && showProgressBar)  cat("\n") #ensure skipping line after computations
      nEvals = progcount + nEvals #update the number of evaluations (from progress)
      likVal = -foo$min #obtain estimated maximum likelihood value
      if(verbose) print(paste0("Maximum point found at: loglik=",round(likVal,2)))
  #    signif(.convBack(foo$est,nC, modTypes),2)

      #check if a better solution      
      if(likVal>maxL) {
        maxPhi = foo$estimate #store estimate
        maxL = likVal #store maximum
      }
    },error=function(e) print(e) )#,finally = {nITERinf <- nITERinf + 1} ) #end trycatch (update counter)
  } #end for each start values

############################OPTIM DONE#################
  validOptim = !is.na(maxPhi[1]) #check if valid optimization was found
  
  #Post-operations: Calculate 1) marker specific likelihood 2) Deconvolution 3) Model validation
  #1) Obtain loglik per marker:
  max_logliki = setNames(rep(NA,length(c$markerNames)),c$markerNames)
  DClist = list() #init as nothing (can also happen if full conditional)
  validTable = NULL
  maxHessian = NULL
  maxSigma <- matrix(NA,np,np)#Set as NA
  if(validOptim) {
    if(verbose) print("Optimizing done. Proceeding with post-calculations...")
    
    #Ensure that MxResult is correct order for the unknowns
    largePhi = 1000 #impute with this value if nan or inf (may affect hessian)
    maxPhi[is.nan(maxPhi)] = largePhi  #Handle that Mx-part of phi can have odd values on Mx-zero-boundaries
    thetahatFull = .convBack(maxPhi,nC, modTypes) #OBTAIN FULL PARAMETER LENGTH    
    thetahatUnknowns = .getThetaUnknowns(thetahatFull,nC,modTypes,inclLastMx=TRUE)
    thetahatUnknowns[1:nC] = .getMxValid(thetahatUnknowns[1:nC],nC,c$nU,c$hasKinship)
    maxPhi = .getPhi(thetahatUnknowns[-nC],nC,modTypes) #ensure a valid phi (convert back)

    #NEED TO CHECK IF ANY INFINITE ON PHI-estimate (FILL IN WITH LARGE NUMBER)
    if(nC>1) {   #Handle that Mx-part of phi can have odd values on Mx-zero-boundaries
      isMxRange = 1:(nC-1) #obtain range of Mx
      fillAsInf = is.infinite(maxPhi[isMxRange]) | is.nan(maxPhi[isMxRange])
      maxPhi[isMxRange[fillAsInf]] = largePhi #gives Mx=0
    }
    if(any(modTypes[-1])) { #check if any stutter model used:
      isStuttRange = nC + 1 + as.integer(modTypes[1]) + which(modTypes[-1]) #get Stutter range
      fillAsInf = is.infinite(maxPhi[isStuttRange]) | is.nan(maxPhi[isStuttRange])
      maxPhi[isStuttRange[fillAsInf]] = -largePhi #Gives StuttProp=0
    }
    #if(verbose && any(abs(validPhi-maxPhi) > 1e-6)) print("NOTE: Optimized Mx solution was reordred in order to be valid!")

    #CALCULATE COVARIANCE MATRIX:
    maxHessian = numDeriv::hessian(negloglikYphi,maxPhi,progressbar=FALSE)
    #maxHessian2 = Rdistance::secondDeriv(maxPhi,negloglikYphi,progressbar=FALSE)
    try({ #Avoid crash just in case maxHessian  is not valid
      maxSigma = MASS::ginv(maxHessian) #Use Pseudoinverse
    })
    
    thetahat2 = .convBack(maxPhi,nC, modTypes) #OBTAIN FULL PARAMETER LENGTH    obj$loglik(as.numeric(thetahat2) );   #repeat this to calc marker specific values for the MLE params
    negloglikYphi(maxPhi,progressbar = FALSE); #repeat one more time to evaluate the "correct" likelihood
    
    #NOTE THAT HERE IT IS POSSIBLE TO CALL obj$calcGenoWeightsMax to get best precision.
    max_logliki = as.numeric( obj$logliki() ) #get marker specific likelihoods  (ensure it is a vector)
    names(max_logliki) = c$markerNames
    max_loglikiSUM = sum(max_logliki) #get sum 
    #negloglikYphi(phi=maxPhi,FALSE)  #equal
    if(max_loglikiSUM>maxL) maxL = max_loglikiSUM #set highest obtained

    #2) Obtain marginal probs of deconvolved profiles
    if(any(c$nUnknowns>0)) {
      DClist = obj$calcMargDC(); #OBTAIN DC RESULTS FROM C++ code
      sep = "/" #separator
      genoList <- c$genoList
      missesGenoList = is.null(genoList) #indicator of using SNP-module
      genoNames  <- NULL
      if(missesGenoList) { #Prepare genotype names (vectorized)
        hetGenoNames = matrix(c$alleleNames,nrow=2)
        genoNames = cbind(paste0(hetGenoNames[1,],sep,hetGenoNames[1,]), #A/A
                          paste0(hetGenoNames[1,],sep,hetGenoNames[2,]), #A/B
                          paste0(hetGenoNames[2,],sep,hetGenoNames[2,])) #B/B
      }
      nUnknowns  <- c$nUnknowns
      for(markerIdx in seq_along(DClist)) { #this is still fast if few operations
        #  markerIdx = 2
        DClist[[markerIdx]] = DClist[[markerIdx]]/rowSums(DClist[[markerIdx]]) #normalize
        if(missesGenoList) { 
          colnames(DClist[[markerIdx]]) = genoNames[markerIdx,] #insert directly
        } else {
          genos = c$genoList[[markerIdx]] #obtain genotypes
          colnames(DClist[[markerIdx]]) = paste0(genos[,1],sep,genos[,2])
        }
      }
      names(DClist) = c$markerNames
    }
  } #end if not valid optim
  
  #CLOSE after storing time
  time = ceiling(as.numeric(Sys.time() - start_time, units="secs")) #obtain time usage in seconds
  if(verbose) {
    print(paste0("Calculation time: ", .secondToTimeformat(time), " (HH:MM:SS)")) 
    print("-------------------------------------")
  } 
    
  obj$close() #free memory
   #.secondToTimeformat(time)

#########################################################
  #POST-PROCESSING... Calculate hessian
  fit = .getFittedParams(maxPhi,maxSigma,nC,modTypes)
  fit$maxHessian = maxHessian #store this as well
#  fit$thetaSE
#  fit$thetahat2
  
  detSIGMA = determinant(fit$thetaSigma)$mod[1] #calculate determinant
  if((is.na(detSIGMA) || is.infinite(detSIGMA)) && verbose) print("WARNING: The model is probably overstated, please reduce the model and fit it again!") 
  
  #laplace approx and handle if maxL is maximum size:
  if(abs(maxL)== .Machine$double.xmax) maxL = -Inf #its infinite
  logmargL <- 0.5*(np*log(2*pi)+detSIGMA) + maxL #get log-marginalized likelihood
  if(is.na(logmargL)) logmargL = -Inf #special handle here
  
  nUnknown = c$nU - as.integer(c$hasKinship) #number of Mx params to be restricted
  if(nUnknown>1) { #adjust if more than 1 unknown 
    logmargL <- lfactorial(nUnknown) + logmargL #log(factorial(nU)) + logmargL #get adjusting for symmetry of unknowns
  }
  #prepare return variable
  fit <- c(fit,list(loglik=maxL,logmargL=logmargL, logliki=max_logliki, nEvals=nEvals, time=time)) #append
  model <- list(nC=nC,nU=c$nU,samples=samples,popFreq=popFreq,refData=refData,condOrder=condOrder,knownRef=knownRef,BWS=BWS,FWS=FWS,DEG=DEG,prC=pC, AT=AT,fst=fst,
                lambda=lambda,kit=kit,minF=minF,normalize=normalize,knownRel=knownRel,ibd=ibd,priorBWS=priorBWS,priorFWS=priorFWS, adjQbp=adjQbp,dynThresh=dynThresh,
                MAEmarker=MAEmarker, SNPmodule=SNPmodule)
  ret <- list(fit=fit,model=model,nDone=nDone,steptol=steptol,prepareC=c,resttol=resttol,thetaPresearch=thetaPresearch,restprop=restprop) 
  ret$model$threshT = AT #make a copy (used in plotTop functions)
  ret$modelType = modTypes #obtain model type directly)
  ret$DCmargList = DClist #attach the DC list 
  ret$MLEvalidTable = validTable #attach the MLE validation list 
  return(ret)
}