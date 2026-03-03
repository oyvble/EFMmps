#ifndef EFMBASE_H
#define EFMBASE_H

#include <RcppArmadillo.h>
#include <vector>

class EFMbase {
public:
    virtual ~EFMbase() {}

    // These must match how you use efmStorage in ExposedClass:
    virtual void prepare(int NOC) = 0;
    virtual double restrictGenos(double restGenoThresh) = 0;
    virtual double calcLogLik(std::vector<double> theta, bool keepMax = false) = 0;
    virtual Rcpp::List calcMargDC() = 0;
    virtual Rcpp::List calcValidMLE() = 0;
    arma::vec m_loglikMarkers;
};

#endif
