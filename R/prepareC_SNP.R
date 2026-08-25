#' @title prepareC_SNP
#' @author Oyvind Bleka
#' @description Preparing C++ calls (structure data into vectors)
#' @param nC Number of contributors in model.
#' @param sample The evidence sample with structure= list(adata[locus,],hdata[locus,]). Note that replicates are stored with  appended hdata matrix instead of multiple list elements (extra columns)
#' @param popFreq A list of allele frequencies for a given population.
#' @param refData Reference objects has locus-list element [[i]] with a list element 'r' which contains a 2 long vector with alleles for each references.
#' @param condOrder Specify conditioning references from refData (must be consistent order). For instance condOrder=(0,2,1,0) means that we restrict the model such that Ref2 and Ref3 are respectively conditioned as 2. contributor and 1. contributor in the model. 
#' @param knownRef Specify known non-contributing references from refData (index). For instance knownRef=(1,2) means that reference 1 and 2 is known non-contributor in the hypothesis. This affectes coancestry correction.
#' @param AT The analytical threshold given. Used when considering probability of allele drop-outs.
#' @param pC A numeric for allele drop-in probability. Default is 0.
#' @param lambda Parameter in modeled peak height shifted exponential model. Default is 0.
#' @param fst is the coancestry coeffecient. Default is 0.
#' @param knownRel gives the index of the reference which the 1st unknown is related to.
#' @param ibd the identical by decent coefficients of the relationship (specifies the type of relationship)
#' @param dynThresh Possible to specify a dynamic threshold (also called fractional)
#' @return ret A list of data input to call the C++ code with
#' @export 

#refData=NULL; condOrder=NULL; knownRef=NULL; AT=5;pC=0.05;lambda=0.5; fst=0; knownRel=NULL; ibd=NULL; dynThresh=0
prepareC_SNP = function(nC,sample,popFreq, refData=NULL, condOrder=NULL, knownRef=NULL, AT=5,pC=0.05,lambda=0.5, fst=0, knownRel=NULL,ibd=NULL, dynThresh=0) {

  if(is.null(sample$adata)) {
    if(length(sample)>1) stop("Replicates were given, but the SNP-module requires other input structure for this!")
    sample = sample[[1]]
  }
  if(is.null(sample$adata) || is.null(sample$hdata)) stop("Wrong data format were given for evidence profiles!")
  if(is.null(rownames(sample$adata)) || is.null(rownames(sample$hdata))) stop("Rownames of sample (adata or hdata) must be given as marker names!")    
  
  #Check data input:
  nRefData = length(refData) #number of references
  if(!is.null(knownRel)) {
    if(length(knownRel)>1) stop("Multiple related references not possible!")
    if(knownRel>nRefData) stop("Indicated known rel-reference not found!")
  }  
  if(!is.null(knownRef) && any(knownRef>nRefData)) stop("Indicated known non-contributor reference not found!")
  if(!is.null(condOrder)) { #if conditioning on refernces (the positions of the contributors must be correct)
    if(any(condOrder>nRefData) ) stop("Indicated known contributor reference not found!")
    notZero = condOrder[condOrder>0]
    if(! all(sort(notZero,decreasing = FALSE)==seq(1,length(notZero)))) stop("CondOrder must define a sequenced order of positions")
  }
  
  nAlleles0 = 2 #every marker are biallelic
  #PREPROCESS DATA 
  #Important: Sample decides the order of alleles!
  #Criterions:
  #Always two alleles (even if marker dropout or only one allele)
  #Order of alleles for evid must correspond to the once in frequency

  #Obtain the common markers across sample and pop-frequency
  locs_evid = rownames(sample$adata) #obtain locus names
  locs_freq = rownames(popFreq) #obtain locus names
  locs = intersect(locs_evid,locs_freq) #common for both
  nLocs = length(locs) #number of markers
  nReps = ncol(sample$hdata)/2L #Obtain replicate and marker names etc
  
  #Prepare evid data (Sample)
  adata = sample$adata[locs,,drop=FALSE] #obtain adata
  swap = adata[,2]<adata[,1]
  adata[swap,] = adata[swap,2:1]
  hdata = sample$hdata[locs,,drop=FALSE]
  for(r in seq_len(nReps)) {
    r_offset = 2*(r-1) #obtain the replicate offset
    hdata[swap, r_offset + (1:2)] = hdata[swap, r_offset + (2:1)] #this must be updated for replicates
  }

  #Prepare freq data (popFreq)
  popFreq = popFreq[locs,,drop=FALSE]
  fdata = as.numeric(popFreq[,2])
  fdata = cbind(fdata,1-fdata)
  swap = adata[,1]!=popFreq[,1] #need to swap those not fitting
  fdata[swap,] = fdata[swap,2:1]
  

  #Prepare hyp params
  ATv = rep(AT,nLocs) #LOD
  pCv = rep(pC,nLocs) #dropout prob
  fstv = rep(fst,nLocs) #theta correction
  lambdav = rep(lambda,nLocs) #lambda used for dropin
  
  #Update AT if dyn-threshold given
  sumYavg = rowSums(hdata)/nReps #get sum reads per marker (and take average across samples)
  if(dynThresh>0) {
    dynAT = dynThresh*sumYavg
    ATv = pmax(ATv,dynAT) #Update if dynThresh gave higher AT
  }
  
  #PREPARE LONG-DATA VECTORS:
  YvecLong <- as.numeric(t(hdata))
  FvecLong <- as.numeric(t(fdata))
  alleleNames <- as.character(t(adata))

  #PREPARE DROPIN VECTOR
  sdata = hdata - ATv #shifting data
  isNeg = sdata<0 #indicate negative observations after shift
#  sdata[] = 0 #force minimum as zero
  diMat = log(pCv) + log(lambdav) - lambdav*sdata # dexp(x)=l*e(-lx)
  DvecLong = as.numeric(t(diMat)) #vectorize
  DvecLong[is.infinite(DvecLong)] = -1e+100 ##insert large negative number
#  range(DvecLong)
  if(nReps==1) {
    DvecLong = log(FvecLong) + DvecLong #also add frequencies
  } else {
    stop("NOT IMPLEMENTED")    
  }
 
  #OBTAIN Hypothesis based information:
  #Obtain number of conditional references
  refNamesCond = NULL
  if(!is.null(refData) && !is.null(condOrder)) {
    if(is.null(names(refData))) names(refData) = paste0("ref",seq_along(refData))
    refNamesCond = names(refData)[condOrder] #add reference names that are conditoned on (correct order)
  }
  condRefInds = which(condOrder>0) #indicate which refs to condition on (refers to refData list)
  NOK = length(condRefInds)#sum(condOrder>0) #obtain number of references to condition on 
  if(NOK>nC) stop("Cannot specify more known contributors than the total number!")

  #Obtain number of typed alleles
  nTypedLong = rep(0L, nLocs)
  maTypedMat = matrix(0L, nrow=nAlleles0, ncol=nLocs)
  knownGind <- matrix(-1L,ncol=nLocs,nrow=NOK) #assigned genotype index for known genotypes: default is no references (=-1)
  
  #Preparing Kinship ingredience
  ibd0 = c(1,0,0) #no relation (default)
  if(!is.null(ibd)) ibd0 = ibd #assign
  relGind <- rep(-1L,nLocs) #matrix(-1,ncol=nLocs,nrow=nC) #default is no references (=-1)
  
  #Traversing known reference profiles
  typedRefs = unique( c(condRefInds,knownRef,knownRel) ) #get unique of typed referneces
  for(typed_ref in typedRefs) { #for each known contributor
  # typed_ref =typedRefs[1]
    refAlleles = refData[[typed_ref]] #obtain alleles of ref
    if(is.null(refAlleles) || is.null(ncol(refAlleles)) || ncol(refAlleles)!=2) stop("Wrong data format for reference profiles!")
    if(is.null(rownames(refAlleles))) stop("Rownames of refData elements must be given as marker names!")    
    commonLocs = intersect(locs,rownames(refAlleles)) #obtain loci which are common
    refAlleles = refAlleles[commonLocs,,drop=FALSE]
    hasNA = rowSums(is.na(refAlleles))>0
  #  sum(hasNA)
    refAlleles = refAlleles[!hasNA,,drop=FALSE] #remove NA values (not used)
    swap = refAlleles[,2]<refAlleles[,1]
    refAlleles[swap,] = refAlleles[swap,2:1] #swap vals
    refLocs = rownames(refAlleles)
    insLocs = match(refLocs,locs) #obtain what indices to insert 
    
    ######################
    #insert allele typing#
    ######################
    #refAlleles = refAlleles[1:10,]
    for(a in seq_len(nAlleles0)) {
    #  a=1
      adat_col_a = adata[refLocs,a] #obtain what allele is in column a
      maTypedMat[a,insLocs] = maTypedMat[a,insLocs] + as.integer(refAlleles[,1]==adat_col_a) + as.integer(refAlleles[,2]==adat_col_a)
    }
    nTypedLong[insLocs] = nTypedLong[insLocs] + 2L #increment total typed 
    
    if(!typed_ref%in%c(condRefInds,knownRel)) next #skip if not conditioned or considered as related
    
    ########################
    #insert genotypes index#
    ########################
    isHet = refAlleles[,1]==adata[refLocs,1] & refAlleles[,2]==adata[refLocs,2]
    isHom = !isHet #consider the homozygous variants
    isHom1 = isHom & refAlleles[,1]==adata[refLocs,1]
    isHom2 = isHom & refAlleles[,1]==adata[refLocs,2]
      
    if(typed_ref%in%condRefInds) {
      condRefIdx = condOrder[typed_ref] #get index where ref is condition on
      knownGind[condRefIdx,insLocs[isHom1]] = 0 #first homozygous genotype
      knownGind[condRefIdx,insLocs[isHet]] = 1 #insert as heterozygot (index 1)
      knownGind[condRefIdx,insLocs[isHom2]] = 2 #second homozygous genotype
    }
    if(!is.null(knownRel) && ibd0[1]<1 && typed_ref%in%knownRel) {
      relGind[insLocs[isHom1]] = 0 #first homozygous genotype
      relGind[insLocs[isHet]] = 1 #insert as heterozygot (index 1)
      relGind[insLocs[isHom2]] = 2 #second homozygous genotype
    }
  }
  #all(adata[,1]<adata[,2])

  #Obtain number of knowns per marker (some references may have missing genotypes)
  nKnowns = colSums(knownGind >= 0)  #obtain number of known per marker
  nUnknowns = nC - nKnowns#obtain number of unknowns for marker
  nGenos0 = round( nAlleles0*(nAlleles0+1)/2) #number of genotypes (one contributor)
  #nGenos[markerIdx] ==  nrow(Gmat) #number of genotypes (one contributor)
  nJointGenos = nGenos0^nUnknowns #get number of joint combinations
  nJointGenosTotal = sum(nJointGenos)
  
  #NOTE: DONT STORE BOTH ALLELES FOR FREQ AND nTyped
  FvecLong <- fdata[,1] #use only first allele
  maTypedMat <- maTypedMat[1,] #use only first allele
  
  #Prepare output
  c = list(nMarkers=as.integer(nLocs), peaks=as.numeric(YvecLong),freqs=as.numeric(FvecLong),dropinWeight=as.numeric(DvecLong),
           nTyped=as.numeric(nTypedLong),maTyped=as.numeric(maTypedMat), nReps = as.integer(nReps), markerNames=locs,
           dropinProb=as.numeric(pCv),fst=as.numeric(fstv), AT=as.numeric(ATv),lambda=as.numeric(lambdav),
           knownGind=as.integer(knownGind),NOK=as.integer(NOK), alleleNames=alleleNames,
           ibd=as.numeric(ibd0),relGind=as.integer(relGind), nC=as.integer(nC),
           nKnowns=as.integer(nKnowns),nUnknowns=as.integer(nUnknowns), sumYavg=as.numeric(sumYavg))
 c$refNamesCond = refNamesCond 
 c$hasKinship = any(relGind>=0) #check if kinship were defined
 c$SNPmodule = TRUE
 c$useDEG = FALSE
 c$maxThreads = as.integer(0) #include default value
 return(c)
}
