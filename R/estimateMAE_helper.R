
#helpfunction to get sumY and meanbp vectors
.getSummaryVector = function(c) {
  #c = mle_noMAE$prepareC
  sumY <- meanbp <- rep(NA,c$nMarkers)
  startind1 = 0 #start index (no reps)
  startindR = 0 #start index (all reps)
  for(i in seq_len(c$nMarkers)) { #for each marker
    nAreps = c$nAlleles[i]*c$nRepMarkers[i] #number of alleles over all reps
    ind1 = startind1 + c(1:c$nAlleles[i]) #obtain index of PH vector to use
    indR = startindR + c(1:nAreps) #obtain index of PH vector to use
    sumY[i] <- sum(c$peaks[indR])/c$nRepMarkers[i] #take sum of the peak heights (average over number of reps)
    meanbp[i] <- mean(c$basepair[ind1]) #take sum of the peak heights
    startind1 =  tail(ind1,1)
    startindR =  tail(indR,1)
  }
  tab = cbind(sumY=sumY,meanbp=meanbp)
  rownames(tab) = c$markerNames
  return(tab)
}


.estimateMAE_helper = function(samples, kit=NULL, imputeDropout=NULL) {

  sumYList = lapply(samples, function(sample) sapply(sample, function(x) sum(x$hdata)))
  sumYvec = unlist(lapply(sumYList,names),use.names=FALSE)
  nRepsMarkers = table(sumYvec)
  markers = names(nRepsMarkers)
  sumY = rep(0,length(markers)) 
  for(repidx in seq_along(sumYList)) {
    sumYrep = sumYList[[repidx]]
    indIns = match(names(sumYrep),markers)
    sumY[indIns] = sumY[indIns] + sumYrep
  }
  sumY = sumY/nRepsMarkers
  sumYzero = sumY==0 #get ind of those zero
  if(any(sumYzero)) {
    if(is.null(imputeDropout)) {
      minNotZero = function(x) min(x[x!=0])
      smallestY = min(sapply(sumYList,minNotZero))
      imputeDropout = smallestY/2 #estimate using smallest observed/2
    } else if(length(imputeDropout)>1) {
      imputeMarkers = names(imputeDropout)
      if(is.null(imputeMarkers)) stop("Marker names of imputeMarkers must be given!") 
      indMatch = match(names(sumY[sumYzero]),imputeMarkers)
      imputeDropout = imputeDropout[indMatch]
    }
  }
  sumY[sumYzero] = imputeDropout 
  
  #Obtain molecular size of each marker
  meanbp = NULL
  if(!is.null(kit)) {
    kitinfo = getKit(kit)
    agg = aggregate(kitinfo$Size,by=list(kitinfo$Marker),mean)
    meanbp = setNames(agg[,2],toupper(agg[,1]))
    meanbp = (meanbp[markers]-125)/100 #rearrange order
    
    #estimate degradation param
    th0 <- fitgammamodel(y=sumY,x=meanbp,niter=10,delta=1,offset=0,scale=1) 
    rescale = 2*th0[1]*th0[3]^meanbp #obtain degrad slope
    MaxAtMinBp = max(rescale) #2*th0[1]*th0[3]^min(meanbp)
    rescale = MaxAtMinBp/rescale #rescale factor of degrad slope
    sumY = sumY*rescale #obtain sum peak heights without degradation (neutralized)
  }
  return(sumY)  
}

#Helpfunction to calculate REML estimates of group effects
#Ylist=YmList;tol = 1e-6; maxSteps = 100
.getREML_GroupEffects <- function(Ylist, tol = 1e-6, maxSteps = 100) {
 
  # Per-group summaries
  ybar <- sapply(Ylist, mean)
  n    <- sapply(Ylist, length)
  M    <- length(n)
  N    <- sum(n)
  SSW  <- sapply(seq_along(Ylist), function(i) sum((Ylist[[i]] - ybar[i])^2) )  # within-group SS (not divided)
  eps <- 1e-8 #.Machine$double.eps
  
  # ----- MoM starts -----
  mu   <- sum(n * ybar) / N
  Si2  <- ifelse(n > 1, SSW / (n - 1), 0)
  sig2 <- sum((n - 1) * Si2) / max(N - M, 1); sig2 <- max(sig2, eps)
  
  den  <- sum(n - n^2 / N)
  num  <- sum(n * (ybar - mu)^2) - sig2 * (M - 1)
  
  tau2 <- ifelse(den > 0, max(num / den, 1e-2),  1e-2) #avoid zero as start value

  # Initial A (from MoM)
  denom <- pmax(sig2 + n * tau2, eps)
  Bi    <- (n * tau2) / denom
  A     <- Bi * (ybar - mu) #this is E[A_i | y] (MoM)
  # ----- EM toward REML -----
  for (step in 1:maxSteps) {
    # Update mu (GLS)
    denom <- pmax(sig2 + n * tau2, eps)
    wi    <- n / denom
    mu_new <- sum(wi * ybar) / sum(wi)
    
    # E-step: A_i|y
    Bi <- (n * tau2) / denom
    mA <- Bi * (ybar - mu_new)            # E[A_i | y]
    vA <- pmax(tau2 * (1 - Bi), eps)        # Var[A_i | y]
    
    # M-step: tau2, sig2
    tau2_new <- max(mean(mA^2 + vA),eps)
    sig2_new <- ( sum(SSW) + sum(n * (ybar - mu_new - mA)^2 + n * vA) ) / N
    sig2_new <- max(sig2_new, eps)

    # Convergence (relative change)
    relchg <- max(
      abs(mu_new   - mu)/(abs(mu)   + 1),
      abs(sig2_new - sig2)/(sig2 + 1),
      abs(tau2_new - tau2)/(tau2 + 1)
    )
    mu <- mu_new; sig2 <- sig2_new; tau2 <- tau2_new; A <- mA
    if (relchg < tol) break
  }
# plot(exp(A - mean(A))) 
# plot(ybar,A);abline(lm(A~ybar))
  return(A) #return estimate of group effect
}

