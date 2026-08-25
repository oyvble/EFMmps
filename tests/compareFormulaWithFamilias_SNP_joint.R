library(Familias)

# One SNP marker
freq <- c(A = 0.2, B = 0.8)
alleles = names(freq)
nAlleles=length(freq)
fst <- 0.1

loc <- FamiliasLocus(
  frequencies = freq,allelenames = names(freq),
  name = "snp1",MutationModel = "Equal",MutationRate = 0)

# Parent-child pedigree: R is parent of U
ids = c("R", "U")
ped_RU <- FamiliasPedigree(
  id    = c("R", "U"),
  dadid = c(NA,  "R"),
  momid = c(NA,  NA),
  sex   = c("male", "male")
)
ped_R <- FamiliasPedigree(
  id    = c("R"),
  dadid = c(NA),
  momid = c(NA),
  sex   = c("male")
)

# Helper: Familias likelihood for given typed persons
fam_lik <- function(dat, ped) {
  out <- FamiliasPosterior(
    pedigrees = list(ped),
    loci = list(loc),
    datamatrix = dat,
    prior = 1,
    kinship = fst)
   as.numeric(out$likelihoods)
}

# Helper for a genotype data
genoData <- function(gR, gU=NULL) {
  if(is.null(gU)) {
    return(data.frame(snp1.1 = c(gR[1]),snp1.2 = c(gR[2]),row.names = ids[1])  )
  } else {
    return(data.frame(snp1.1 = c(gR[1],gU[1]),snp1.2 = c(gR[2],gU[2]),row.names = ids)  )
  }
}

# Conditional probability P(gU | gR, parent-child, theta)
elem_familias <- function(gR, gU) {
  dat_R <- genoData(gR)
  dat_RU <- genoData(gR, gU)
  c(fam_lik(dat_RU,ped_RU), fam_lik(dat_R,ped_R))
}

genos = list(rep(alleles[1],2),alleles,rep(alleles[2],2))
familiasCond <- familiasJoint <- familiasMarg <- matrix(NA,length(genos),length(genos))
for(gRidx in seq_along(genos)) {
#  gRidx=1
  gR = genos[[gRidx]] #obtain assumed genotype for related

  #calc probs for familias
  for(gUidx in seq_along(genos)) {
  #gUidx=1
    elems = elem_familias(gR = gR, gU = genos[[gUidx]])
    familiasJoint[gRidx,gUidx] = elems[1]
    familiasMarg[gRidx,gUidx] = elems[2]
    familiasCond[gRidx,gUidx] = elems[1]/elems[2]
  }
}
sum(familiasJoint)
colSums(familiasMarg)
colSums(familiasJoint)
diff = familiasCond - familiasJoint/colSums(familiasJoint)
  #sum(familiasProb)

#Own implementation
#Check with formulae:
ibd = c(0,1,0)
#Prepare conditional prob calculation:
nTyped = rep(0,nAlleles) #locs_overlap,]
totTyped = sum(nTyped)
Pa = function(fa,na,n) (na*fst + (1-fst)*fa)/(1+(n-1)*fst) #helpfunction for allele prob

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


nG = length(genos)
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
sum(J0)
sum(J1)
sum(J2)
myJoint <- ibd[1]*J0 + ibd[2]*J1 + ibd[3]*J2
sum(myJoint)
familiasJoint
  
colSums(matrix(1:2,ncol=2))
margU = colSums(myJoint) #sum across rows
margR = rowSums(myJoint) #sum across columns
condR = myJoint/margR
condR2 <- sweep(myJoint, 1, rowSums(myJoint), "/")
condR[1,]==condR2[1,]
condR[2,]==condR2[2,]
condR[3,]==condR2[3,]


myCond = myJoint/rowSums(myJoint)
familiasCond = familiasJoint/colSums(familiasJoint)


