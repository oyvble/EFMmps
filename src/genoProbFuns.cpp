//helpfunction to get allele probability:
//#include <vector> //vector storage

double prob_a(double Pa, double mm, double nn, double fst) {
	return( (mm*fst + (1-fst)*Pa)/(1+(nn-1)*fst) ); 
}

// Sequential Balding-Nichols probability for a short allele sequence
double pBN_seq(const int *avec, int len, double *Fvec, double fst, double *maTypedvec, double nTyped) {
    double prob = 1.0;
    for (int i = 0; i < len; ++i) {
        int a = avec[i];
        // Count how many times allele a has already appeared in this sequence
        double extraCount = 0.0;
        for (int j = 0; j < i; ++j) if (avec[j] == a) extraCount += 1.0;
        prob *= prob_a( Fvec[a],maTypedvec[a] + extraCount,nTyped + static_cast<double>(i),fst);
    }
    return prob;
}

// Return the other allele in genotype (x,y) after removing one copy of allele a
int get_other_allele(int x, int y, int a) {
    if (x == a) return y;
    if (y == a) return x;
    return -1; // allele a not present
}

double prob_relUnknown(int aindU, int bindU, int Ugind, double *Fvec, double fst, double *maTypedvec, double nTyped, int aindR, int bindR, int Rgind, double *ibd) {
	//Ugind = genotype index of unknown indiviudal 
	//Rgind = genotype index of related indiviudal 		
	//ibd = ibd vector (NOC long)
	
	//int aindU = outG1vec[2*Ugind  ]; //get allele index of genotype g_1 (unknown)
	//int bindU = outG1vec[2*Ugind+1]; //get allele index of genotype g_2 (unknown)
	//int aindR = outG1vec[2*Rgind  ]; //get allele index of genotype g_1 (related)
	//int bindR = outG1vec[2*Rgind+1]; //get allele index of genotype g_2 (related)
	
	bool Uhom = (aindU == bindU);
    bool Rhom = (aindR == bindR);
    double combScaleU = Uhom ? 1.0 : 2.0;
    double combScaleR = Rhom ? 1.0 : 2.0;

    // ------------------------------------------------------------
    // Marginal genotype probability P(g_R)
    // This is the denominator when conditioning on the reference.
    // ------------------------------------------------------------
    int rseq[2] = {aindR, bindR};
    double pR = combScaleR * pBN_seq(rseq, 2, Fvec, fst, maTypedvec, nTyped);

    // If no related genotype is specified, return background genotype probability for U
    if (Rgind == -1) {
        int useq[2] = {aindU, bindU};
        return combScaleU * pBN_seq(useq, 2, Fvec, fst, maTypedvec, nTyped);
    }

    // ------------------------------------------------------------
    // J0: no alleles IBD
    //
    // J0(g_R,g_U) =
    // scaleR * scaleU * pBN(R1,R2,U1,U2)
    // ------------------------------------------------------------
    int seqJ0[4] = {aindR, bindR, aindU, bindU};
    double J0 = combScaleR * combScaleU * pBN_seq(seqJ0, 4, Fvec, fst, maTypedvec, nTyped);

    // ------------------------------------------------------------
    // J1: one allele IBD
    //
    // J1(g_R,g_U) =
    // sum_a pBN(a, r_other, u_other)
    //
    // where a is an allele present in both g_R and g_U.
    //
    // This matches your modified R formula:
    //
    // J1 += pBN(c(a, r_other, u_other))
    //
    // No combScaleR, combScaleU, nR*nU, or 0.25 factor.
    // ------------------------------------------------------------
    double J1 = 0.0;
    int sharedCandidates[2] = {aindR, bindR};
    for (int j = 0; j < 2; ++j) {
        int shared = sharedCandidates[j];

        // Avoid double-counting same candidate allele when R is homozygous.
        if (j == 1 && sharedCandidates[1] == sharedCandidates[0]) continue;

        // The IBD allele must be present in U.
        if (shared != aindU && shared != bindU) continue;
        int r_other = get_other_allele(aindR, bindR, shared);
        int u_other = get_other_allele(aindU, bindU, shared);
        if (r_other < 0 || u_other < 0) continue;

        int seqJ1[3] = {shared, r_other, u_other};

        J1 += pBN_seq(seqJ1, 3, Fvec, fst, maTypedvec, nTyped);
    }

    // ------------------------------------------------------------
    // J2: both alleles IBD
    //
    // J2(g_R,g_U) =
    // scaleR * pBN(R1,R2), only if g_R == g_U.
    // ------------------------------------------------------------
    double J2 = 0.0;
    bool sameGenotype = (aindR == aindU && bindR == bindU) || (aindR == bindU && bindR == aindU);
    if (sameGenotype) {
        int seqJ2[2] = {aindR, bindR};
        J2 = combScaleR * pBN_seq(seqJ2, 2, Fvec, fst, maTypedvec, nTyped);
    }

    // Joint probability P(g_R, g_U | relationship)
    double joint = ibd[0] * J0 + ibd[1] * J1 + ibd[2] * J2;

    // Conditional probability P(g_U | g_R, relationship)
    double cond = joint / pR;
    return cond;
}
