fitStartValues = function(c, DEG=FALSE, distr="Gamma") {
  
  if(!is.null(c$SNPmodule) && c$SNPmodule) {
    y = c$sumYavg #these are the data
    
    #Impute zero-values
    minY = min(y[y>0]) #get minimum observed (non-zero)
    y[y==0] = minY/2

    #Obtain sufficient statistics and close to MoM estimates
    ybar <- mean(y)
    ystar <- log(ybar) - mean(log(y))
    alpha_hat <- (3 - ystar + sqrt((ystar - 3)^2 + 24 * ystar)) / (12 * ystar)
    th1_hat <- ybar / 2
    th2_hat <- sqrt(2 / alpha_hat)
    th0 = c(th1_hat,th2_hat)    

    #h <- hist(y,breaks=25,probability=T)
    #lines(h$mids,dgamma(h$mids,shape=2/th0[2]^2,scale=th0[1]*th0[2]^2),col="black",lwd=2)
    
  } else {
    #Prefitting data based on the model for sum of the peak heights  to find proper startvalues for MLE 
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
    if(!DEG) meanbp = NULL
    th0 <- fitgammamodel(y=sumY,x=meanbp,niter=10,delta=1,offset=0,scale=1) 
  }
  return(th0)
  
}