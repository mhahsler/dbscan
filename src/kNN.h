#ifndef KNN_H
#define KNN_H

#include <Rcpp.h>
#include "ANN/ANN.h"

using namespace Rcpp;

// returns knn + dist
// [[Rcpp::export(rng = false)]]
List kNN_int(NumericMatrix data, int k,
             int type, int bucketSize, int splitRule, int shrinkRule, double approx);

#endif
