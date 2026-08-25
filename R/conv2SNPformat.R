##########################################################
#Helpfunctions to convert to SNP profiles from EFM-format#
##########################################################
#Makes it possible to run SNPmodule

evid2SNPformat = function(samples) {
  #locNameList = lapply(samples,names)
  nSamples = length(samples)
  alleleMat = lapply(samples, function(sample) t(sapply(sample, function(x) x$adata)))
  readMat = lapply(samples, function(sample) t(sapply(sample, function(x) x$hdata)))
  ret = list(adata=alleleMat[[1]],hdata=readMat[[1]])
  if( any(rownames(ret$adata)!=rownames(ret$hdata)) ) stop("Wrong SNP rownames in sample!")
  if(nSamples>1) {
    for(s in 2:nSamples) {
      if( any(rownames(ret$adata)!=rownames(alleleMat[[s]])) ) stop("Wrong SNP rownames in sample!")
      if( any(rownames(ret$hdata)!=rownames(readMat[[s]])) ) stop("Wrong SNP rownames in sample!")
      check1 = alleleMat[[s]][,1]!=ret$adata[,1]
      check2 = alleleMat[[s]][,2]!=ret$adata[,2]
      if(any(check1) || any(check2)) stop("Wrong format for replicates!")
      ret$hdata = cbind(ret$hdata,readMat[[s]])
    }
  }
  return(ret)
}

ref2SNPformat = function(refData) {
  alleleMat1 = lapply(refData, function(ref) t(sapply(ref, function(x) unlist(x))))
  #alleleMat2 = lapply(refData, function(ref) t(sapply(ref, function(x) x$adata)))
  return(alleleMat1)
}

freq2SNPformat = function(popFreq) {
  popFreqSNP = cbind(sapply(popFreq,function(x) names(x)[1]),     
                     sapply(popFreq,function(x) x[1]))
  rownames(popFreqSNP) = names(popFreq)
  return(popFreqSNP)
}