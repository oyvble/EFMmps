
# EFMmps
An R package for probabilistic interpretation and deconvolution of sequencing-based DNA mixtures. It extends the EuroForMix framework by incorporating marker-specific amplification efficiency (MAE), accounting for heterogeneous amplification across markers in MPS data.

The package provides methods for estimating MAE directly from the evidence profile, without requiring external calibration data, and supports both SNP and STR/Microhaplotype mixture analysis. The resulting model can improve contributor genotype prediction and deconvolution, particularly for high-density sequencing panels.

EFMmps is designed to remain computationally feasible for large MPS datasets containing thousands of markers.

## Installation

Installation for Windows: Open R (v4.2 or newer) and write

``` r
install.packages(c('numDeriv'))
install.packages('https://github.com/oyvble/EFMmps/releases/download/v1.3.2/EFMmps_1.3.2.zip',repos=NULL,type='win.binary')

```

Alternative installation directly from source through GitHub (requires
R-tools):

``` r
install.packages("remotes")
remotes::install_github("oyvble/EFMmps")
```

## Command line tutorial

#### Step 1: Import data and set settings

``` r
library(EFMps) #load package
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
AT = 60 #put 60 to remove alleles in one replicate but not the other
pC = 0.05
lam = 0.01
fst = 0.02
```


#### Step 2: Perform calculations (no references)
Hypothesis: Two unrelated unknowns 

``` r
#Fit with ordinary module
mle1 = calcMLE(nC=NOC,samples=samples1,popFreq=popFreq,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=FALSE)
DC1 = deconvolve(mle1)

#Fit with SNP module (convert data first)
samplesSNP = evid2SNPformat(samples1)
popFreqSNP = freq2SNPformat(popFreq)

mle2 = calcMLE(nC=NOC,samples=samplesSNP,popFreq=popFreqSNP,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=TRUE)
c(mle1$fit$loglik,mle2$fit$loglik)
cbind(mle1$fit$thetahat2,mle2$fit$thetahat2)
DC2 = deconvolve(mle2)

#compare DC output
DC2$genoProb[,,1:2]
DC1$table2[1:2,]
```

#### Step 3: Estimate MAE (empirical with shrinkage)
``` r
sumY = rowSums(samplesSNP$hdata)#/length(samples1)
MAEest1 = estimateMAE(sumY=sumY,MAEshrink=1)
           
mle1 = calcMLE(nC=NOC,samples=samples1,popFreq=popFreq,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=FALSE,MAEmarker = MAEest1)
mle2 = calcMLE(nC=NOC,samples=samplesSNP,popFreq=popFreqSNP,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=TRUE,MAEmarker = MAEest1)
c(mle1$fit$loglik,mle2$fit$loglik)
cbind(mle1$fit$thetahat2,mle2$fit$thetahat2)
```

#### Step 4: Perform calculations (with references)
Hypothesis: P1 + one unrelated unknown 

``` r
cond = c(1,0)
#Fit with ordinary module
mle1 = calcMLE(nC=NOC,samples=samples1,refData=refData,condOrder=cond,popFreq=popFreq,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=FALSE,MAEmarker = MAEest1)
mle1$fit$thetahat2
DC1 = deconvolve(mle1)

#Fit with SNP module (convert data first)
refsSNP = ref2SNPformat(refData)

mle2 = calcMLE(nC=NOC,samples=samplesSNP,refData=refsSNP,condOrder=cond,popFreq=popFreqSNP,AT=AT,pC=pC,lambda=lam,fst=fst,SNPmodule=TRUE,MAEmarker = MAEest1)
c(mle1$fit$loglik,mle2$fit$loglik)
cbind(mle1$fit$thetahat2,mle2$fit$thetahat2)
DC2 = deconvolve(mle2)

#compare DC output
DC2$genoProb[,,1:2]
DC1$table2[1:2,]
```
