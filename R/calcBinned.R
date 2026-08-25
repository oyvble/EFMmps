#' @title calcBinned
#' @author Oyvind Bleka
#' @description Perform separate mle fits on separate bins
#' @param nC Number of contributors in model.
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
#' @param fst is the coancestry coeffecient. Default is 0.
#' @param knownRel gives the index of the reference which the 1st unknown is related to.
#' @param ibd the identical by decent coefficients of the relationship (specifies the type of relationship)
#' @param minF The freq value included for new alleles (new alleles as potential stutters will have 0). Default NULL is using min.observed in popFreq.
#' @param normalize Whether normalization should be applied or not. Default is FALSE.
#' @param steptol Argument used in the nlm function for faster return from the optimization (tradeoff is lower accuracy).
#' @param nDone Number of optimizations required providing equivalent results (same logLik value obtained)
#' @param verbose Whether to print progress of optimization
#' @param priorBWS Prior function for BWS-parameter. Flat prior on [0,1] is default.
#' @param priorFWS Prior function for FWS-parameter. Flat prior on [0,1] is default.
#' @param maxThreads Maximum number of threads to be executed by the parallelization
#' @param adjQbp Indicate whether fragmenth length of Q-allele is based on averaged weighted with frequencies
#' @param resttol Restriction tolerance used to restrict genotype outcome. 0=No restriction, 1=Full restriction.
#' @param dynThresh Possible to specify a dynamic threshold (also called fractional)
#' @param useDynMax Whether maximum is used for Dynamic threshold
#' @param MAEmarker Marker amplification parameter (assumed fixed)
#' @param nBins Number of bins of separate mle fit
#' @param doDC Whether deconvolution should be applied
#' @param keepMLE Whether mle fitted objects (output from calcMLE) for each bin should be stored (and returned)
#' @param SNPmodule Whether SNP module should be applied (dynThresh/parallelization differs)
#' @return Fitted maximum likelihood object (binned)
#' @export 

#nC=NOC;samples=samplesUse;refData=NULL; condOrder = NULL; knownRef = NULL; kit=NULL; DEG=F;BWS=F;FWS=F; 
#nBins=4; knownRel=NULL;ibd=NULL;minF=NULL;normalize=TRUE;steptol = 1e-4;nDone=3
#MAEmarker=NULL;doDC=TRUE;keepMLE=TRUE;SNPmodule = FALSE
#verbose=FALSE;priorBWS=NULL;priorFWS=NULL;maxThreads=0; adjQbp = FALSE;resttol=1e-6

calcBinned = function(nC,samples,popFreq, refData=NULL, condOrder = NULL, knownRef = NULL, kit=NULL,DEG=FALSE,BWS=FALSE,FWS=FALSE,
                   AT=50,pC=0.05,lambda=0.01,fst=0,knownRel=NULL,ibd=NULL,minF=NULL,normalize=TRUE,steptol = 1e-4,nDone=3,
                   verbose=FALSE,priorBWS=NULL,priorFWS=NULL, maxThreads=0, adjQbp = FALSE, resttol=1e-6, dynThresh=0, useDynMax=TRUE, MAEmarker=NULL, 
                   nBins=10, doDC=TRUE,keepMLE=TRUE,  SNPmodule = FALSE) {
  

    locs_freqs <- names(popFreq)
    locs_sample <- unique(unlist(lapply(samples,function(x) names(x))))
    #if(!all(locs_sample%in%locs_freqs)) stop("Missing frequencies")
   # NOC = length(strsplit(sampleNameVec[1],"_")[[1]]) #Obtain number of contributor based on name
    locs_use = intersect(locs_sample,locs_freqs)

    #Obtain sumPH per marker
    sumPH = rep(NA,length(locs_use))
    for(l in seq_along(locs_use)) {
      #    l=1
      reads = sapply(samples,function(x) sum(x[[locs_use[l]]]$hdata))
      sumPH[l] = mean(reads)
    }
    
    #Make the binning:
    binSize = ceiling(length(locs_use)/nBins)
    nExtra = binSize*nBins - length(locs_use)
    binOrder = order(sumPH,decreasing=TRUE)
    binSizes = rep(binSize,nBins)
    if(nExtra>0) binSizes[1:nExtra] = binSizes[1:nExtra] - 1
    cumBinSizes = cumsum(c(0,binSizes))
    

    #Function for the binnning
    dcList = list()
    mleList = list()
    thetaMatrix = NULL   
    logLikMarker = NULL
    for(bin in 1:nBins) {
      #   print(bin)
      #obtain markers for the bin
      binRange = seq_len(binSizes[bin]) + cumBinSizes[bin] 
      markerUse = locs_use[binOrder[binRange]] 
      popFreq_bin = popFreq[markerUse]
      getSubsetList = function(Xlist) lapply(Xlist, function(m) m[markerUse])
      samplesUse_bin = getSubsetList(samples)
      refDataUse_bin = NULL
      if(!is.null(refData)) {
        refDataUse_bin = getSubsetList(refData)
        if(any(markerUse%in%names(refData))) refDataUse_bin = refData[markerUse] #in case of other format on references
      }  
      
      #perform calculations
      mle = calcMLE(nC,samplesUse_bin,popFreq_bin,refDataUse_bin,condOrder=condOrder, knownRef=knownRef, 
                    kit=kit,DEG=DEG,BWS=BWS,FWS=FWS,AT=AT,pC=pC,lambda=lambda,fst=fst,
                    knownRel=knownRel,ibd=ibd,minF=minF,normalize=normalize,
                    steptol=steptol,nDone=nDone, verbose=verbose,priorBWS=priorBWS,priorFWS=priorFWS, 
                    maxThreads=maxThreads, adjQbp=adjQbp, resttol=resttol, dynThresh=dynThresh, useDynMax=useDynMax, MAEmarker=MAEmarker,SNPmodule=SNPmodule)
      
      if(keepMLE) mleList[[bin]] = mle #store model fit
      thetahat = mle$fit$thetahat2 #extract estimates
      if(is.na(thetahat[1])) next #skip if not converged model

      if(doDC) dcList[[length(dcList)+1]] = deconvolve(mle)       
      thetaMatrix = rbind(thetaMatrix,thetahat)     
      logLikMarker = c(logLikMarker,mle$fit$logliki)
    }
    
    #Combining DC-results by extending the tables:
    dcObj = NULL
    for(bin in seq_along(dcList)) {
      #        bin=2
      if(bin==1) {
        dcObj = dcList[[bin]]
      } else {
        dc = dcList[[bin]]
        elems = names(dc)
        elems = elems[!grepl("rank",elems)]
        for(elem in elems) {
          #            elem=elems[2]
          dcObj[[elem]] = rbind(dcObj[[elem]],dc[[elem]])   
        }
      }
    }
    ret = list(MLE=mleList, DC=dcObj,thetaMatrix=thetaMatrix,logLikMarker=logLikMarker)
    return(ret)      
}






