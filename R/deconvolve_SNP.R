#' @title deconvolve_SNP
#' @author Oyvind Bleka
#' @description Gives fast DC info for SNP module
#' @details The procedure calculates the likelihood for each single locus. Then it combines the most probable genotypes from each loci to produce a ranked list of deconvolved profiles.
#'
#' @param mlefit Fitted object using calcMLE/contLikMLE function.
#' @export

deconvolve_SNP = function(mlefit) {
  c <- mlefit$prepareC
  if (!isTRUE(c$SNPmodule)) stop("deconvolve_SNP() is only for SNPmodule=TRUE")
  sep = "/"
  DCmargList <- mlefit$DCmargList
  locs <- c$markerNames
  nMarkers <- length(locs)
  nC <- c$nC #number of contributors
  contrcn <- paste0("C", seq_len(nC)) #name of contributors
  
  # Dense arrays: fastest and simplest for SNPs
  # Dimensions:
  #   genoProb   = [contributor(nC), genotype(3), marker(nMarkers)]
  #   alleleProb = [contributor(nC), allele(2), marker(nMarkers)]
  genoProb <- array( 0, 
    dim = c(nC,3L, nMarkers),
    dimnames = list(
      Contributor = contrcn,
      Genotype = c("g1", "g2", "g3"),
      Marker = locs
    ))
  
  alleleProb <- array( 0,
    dim = c(nC, 2L, nMarkers),
    dimnames = list(
      Contributor = contrcn,
      Allele = c("a1", "a2"),
      Marker = locs
    ))
  
  #Storing geno and allele names
  genoLabels <- matrix(NA_character_, nrow = nMarkers, ncol = 3L,
                       dimnames = list(locs, c("g1", "g2", "g3")))
  alleleLabels <- matrix(NA_character_, nrow = nMarkers, ncol = 2L,
                         dimnames = list(locs, c("a1", "a2")))

  letters = c("A","C","T","G")
  GsetLookUp = matrix(list(),ncol=4,nrow=4,dimnames=list(letters,letters))
  for(a1 in letters) {
    for(a2 in letters) {
      GsetLookUp[[a1,a2]] = c(paste0(a1,sep,a1),paste0(a1,sep,a2),paste0(a2,sep,a2))
      
    }
  }
  uindBool0 <- rep.int(TRUE, nC)
  NOK0 <- c$NOK #number of conditional references
  alleleNames = c$alleleNames #copy for faster access
  for (markerIdx in seq_len(nMarkers)) {
#    markerIdx = 4
    loc <- locs[markerIdx]
    DCmarg <- DCmargList[[loc]] #obtain marginal genoProb for unknowns
    
    # Obtain genotype labels for this marker
    alleles = alleleNames[(markerIdx-1L)*2 + (1:2)] #allele names of marker
    A1 = alleles[1]
    A2 = alleles[2]
    Gset1 <- GsetLookUp[[A1,A2]]
    alleleLabels[markerIdx, 1] <- A1
    alleleLabels[markerIdx, 2] <- A2
    genoLabels[markerIdx, ] <- Gset1
    
    #Update kind/uind vectors
    #if known contributors these are adjusted, and probs assigned as one
    uindBool <- uindBool0 #simply copy
    if (NOK0 > 0L) { 
      knownGind <- c$knownGind[(markerIdx - 1L) * NOK0 + seq_len(NOK0)]
      kind <- which(knownGind != -1L)
      if (length(kind) > 0L) {
        genoProb[cbind(kind, knownGind[kind] + 1L, markerIdx)] <- 1
        uindBool[kind] = FALSE #dont evaluate these
      } 
    } 
    
    # Fill genotype probabilities for unknowns
    # DCmarg is assumed to be [nUnknown x 3]
    if (any(uindBool)) { #if any unknowns
      genoProb[uindBool, , markerIdx] <- DCmarg
    }

    # Allele probabilities:
    # P(a1 present) = P(a1/a1) + P(a1/a2)
    # P(a2 present) = P(a1/a2) + P(a2/a2)
    alleleProb[, 1, markerIdx] <- genoProb[, 1, markerIdx] + genoProb[, 2, markerIdx]
    alleleProb[, 2, markerIdx] <- genoProb[, 2, markerIdx] + genoProb[, 3, markerIdx]
    
  }
  
  return(list(
    genoProb = genoProb,
    alleleProb = alleleProb,
    genoLabels = genoLabels,
    alleleLabels = alleleLabels
  ))
}
