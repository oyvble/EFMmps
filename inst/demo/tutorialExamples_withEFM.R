#Testing that the numerical calculation of loglik is correct (for SNP data)
library(EFMmps);library(euroformix)
examples = paste(path.package("EFMmps"),"examples",sep=.Platform$file.sep)
popfn = paste(examples,paste0("SNP_freq.csv"),sep=.Platform$file.sep)
evidfn = paste(examples,paste0("SNP_evids.csv"),sep=.Platform$file.sep)
reffn = paste(examples,paste0("SNP_refs.csv"),sep=.Platform$file.sep)

#Obtain data:
popFreq = freqImport(popfn)[[1]] #obtain list with population frequencies
samples = sample_tableToList(tableReader(evidfn)) #use only first replicate #,threshT)
refData = sample_tableToList(tableReader(reffn))
samples1 = samples[1] #use only 1 replicate

#Set common settings for all markers:
NOC = 2
AT = 1 #put 60 to remove alleles in one replicate but not the other
pC = 0.05
lam = 0.01
fst = 0.02

###############
#NO REFERENCES#
###############

#Fit with ordinary module
mle1 = euroformix::calcMLE(nC=NOC,samples=samples1,popFreq=popFreq,AT=AT,pC=pC,lambda=lam,fst=fst,DEG=FALSE,BWS=FALSE,FWS=FALSE )
mle1$fit$thetahat2
DC1 = euroformix::deconvolve(mle1)

valid=validMLEmodel(mle1)

#Fit with SNP module (convert data first)
samplesSNP = evid2SNPformat(samples1)
popFreqSNP = freq2SNPformat(popFreq)

mle2 = EFMmps::calcMLE(nC=NOC,samples=samplesSNP,popFreq=popFreqSNP,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=TRUE)
mle2$fit$thetahat2
c(mle1$fit$loglik,mle2$fit$loglik)
DC2 = EFMmps::deconvolve(mle2)
DC2$genoProb[,,1:2]
DC1$table2[1:2,]

