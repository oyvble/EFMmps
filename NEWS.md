
v1.3.2
=============================================
- Updated to correct relationship formulae when using theta-correction. 
- prepareC: exhange SNPmodule with useDynMax as argument to chose Max vs Sum based dynamic threshold.

- Updated C++ code to allow new variable types (saved memory).

v1.3.0
=============================================
- Updated SNP-module to be increadible fast (handles ultra-dense SNPs)
	- Modifying required input for calcMLE
	- New functions utilized: prepareC_SNP
	- Modified codes: 
		- deconvolve_SNP (still takes much time)
		- prepareCobj, fitStartValues, calcMLE  (modified to support SNP-module)		

- deconvolve function was modified to be faster.

v1.2.2
=============================================
- Modifying the MoM initial avoid tau2=0 (.getREML_GroupEffects). Caused MAE=1 estimates.

v1.2.1
=============================================
- Adding shrinkage to the empirical MAE estimation approaches (include MAEshrink param).

v1.2.0
=============================================
- Changing restriction on MAE: mean(log(MAE))=0 instead of mean(MAE)=1.
	- Impacts all MAE approaches, functions:
		- estimateMAE and estimateMAE2
		- calcJointMAP_full

v1.1.0
=============================================
- Adding two approaches that jointly estimates MAE along with theta (calcJointMAP_fast/calcJointMAP_full)
	- Including function calcMLEforMAE for optimizing MAE given theta
	- Adding the possibility to include a prior for sigma (CV) in the calcMLE function (hyppar_sigma)

v1.0.0
=============================================
- Init version where EFMsnp is integrated to the package:
 Two parallel C++ codes to run (SNP mode TRUE/FALSE in calcMLE)

v0.3.2
=============================================
- Updating the MAE2 (empirical) to apply the REML estimates (not only MoM)

v0.3.1
=============================================
- Fixed issue having estimateMAE2 possibly weighting dropouts too much.
- Also fixing issue that stutter effect were not considered

v0.3.0
=============================================
- Adding another method for MAE estimation (estimateMAE2) to use whole profile instead of only the sum per marker.

v0.2.2
=============================================
- Fix warning happening in prepareC when having dropout marker for non-CE (MPS-data formatted as STRINGS).
-> The warning was triggered since the frequency allele names is used to recognize alleles (.getFragLength).
-> There are no practical cause. Same output is occuring since it is a dropout allele "99".

- Updated imputing in estimateMAE function to enable it to be a customized value.

v0.2.1
=============================================
- Updated estimateMAE function

v0.2.0
=============================================
- Go back to parallelization on joint genotypes (EFMsnp is version which do the markers)


##################################
Extension of the euroformix v4.2.4:
Modified code in EFMfastengine.cpp: Model parameter vector argument is extended
- In function calcEvidWeights (L552-L559): 
	Modifying the alleleShape variable by scaling with Marker amplification efficiency (MAE) param.
	
Added argument to function calcMLE:
- MAEmarker: Specifying would change the MAE from one for each marker (marker names must be given).

New main function used to estimate MAE:
- estimateMAE: Performing Bayesian inference of MAE, a method used to avoid overfitting it.
	- The estimate can be conducted independent of any hypotheses or model specification as it 
	only relies on the peak height information.

Modified parallelization to be efficient on the number of markers instead of number of joint genotypes

