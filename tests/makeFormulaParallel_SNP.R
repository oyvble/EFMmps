#rm(list=ls())

nLocs = 10
locs = paste0("Loc ",seq_len(nLocs))
freqs = runif(nLocs,0,1)
alleles = c("A","B")
nAlleles=length(alleles)
genos = list(rep(alleles[1],2),alleles,rep(alleles[2],2))
nG = length(genos)
genoIdxRVec = sample(1:nG,nLocs,replace=TRUE)

ibd = c(0,1,0)
fst <- 0.1

#Prepare conditional prob calculation:
nTyped = rep(0,nAlleles) #locs_overlap,]
totTyped = sum(nTyped)
Pa = function(fa,na,n) (na*fst + (1-fst)*fa)/(1+(n-1)*fst) #helpfunction for allele prob


# One SNP marker implementation
getMyCond1Marker = function(f1,gIdx) {
#  f1=0.2
  freq <- c(A = f1, B = 1-f1 )
  pBN <- function(avec) { #Sequentially BN-formula
    counts <- setNames(nTyped, alleles)
    prob <- 1
    for (i in seq_along(avec)) {
      a <- avec[i]
      prob <- prob * Pa(freq[a], counts[a], i + totTyped - 1)
      counts[a] <- counts[a] + 1
    }
    return(prob)
  }
  alleleCount <- function(g, a) {
    sum(g == a)
  }
  getOther <- function(g, a) {
    g[-match(a, g)]
  }
  J0 <- J1 <- J2 <- matrix(0, nG, nG)#,dimnames = list(names(genos), names(genos)))
  for(gRidx in seq_along(genos)) {
    for(gUidx in seq_along(genos)) {
      
      #    gRidx = 2;gUidx = 1
      Ralleles = genos[[gRidx]]
      Ualleles = genos[[gUidx]]
      
      ## genotype ordering multiplicity
      combScaleR <- ifelse(Ralleles[1] == Ralleles[2], 1, 2)
      combScaleU <- ifelse(Ualleles[1] == Ualleles[2], 1, 2)
      
      ## K0: no alleles IBD
      J0[gRidx, gUidx] = combScaleR*combScaleU*pBN(c(Ralleles,Ualleles))
      
      ## K1: one allele IBD
      for (a in alleles) {
        #      a = alleles[1]
        
        nR <- alleleCount(Ralleles, a)
        nU <- alleleCount(Ualleles, a)
        
        # the IBD alleles must be identical
        #(i.e., both must have the specific allele a)
        if (nR == 0 || nU == 0) next
        r_other <- getOther(Ralleles, a)
        u_other <- getOther(Ualleles, a)
        
        #      J1[gRidx, gUidx] = J1[gRidx, gUidx] + combScaleR * combScaleU * nR * nU * 0.25 * pBN(c(a, r_other, u_other))
        J1[gRidx, gUidx] = J1[gRidx, gUidx] +  pBN(c(a, r_other, u_other))
      }
      
      ## K2: both alleles IBD
      if (gRidx == gUidx) {
        J2[gRidx, gUidx] = combScaleR*pBN(Ralleles)
      }
    }
  }
  myJoint <- ibd[1]*J0 + ibd[2]*J1 + ibd[3]*J2
  myCond = myJoint/rowSums(myJoint)
  return(myCond[gIdx,])
}

condMat = NULL
for(m in 1:nLocs) {
  condMat = rbind(condMat,  getMyCond1Marker(freqs[m],genoIdxRVec[m]))
}

rowSums(condMat)

#Perform vectorization




