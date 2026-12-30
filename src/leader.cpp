//----------------------------------------------------------------------
//                          Leader clustering
// File:                        leader.cpp
//----------------------------------------------------------------------
// Copyright (c) 2026 Michael Hahsler. All Rights Reserved.
//
// This software is provided under the provisions of the
// GNU General Public License (GPL) Version 3 or later
// (see: http://www.gnu.org/licenses/gpl-3.0.en.html)

#include <Rcpp.h>
#include "ann_raii.h"
#include "ANN/ANN.h"
#include "regionQuery.h"

using namespace Rcpp;

// Leader clustering (Hartigan, 1975). Points are processed in the order of
// the rows of data. A point that is not yet assigned becomes a new leader
// and a fixed-radius query claims all still unassigned points within eps.
// This is equivalent to assigning each point to the first leader within
// eps, but only one range query per leader is needed and no neighbor lists
// are stored.

// [[Rcpp::export(rng = false)]]
List leader_int(NumericMatrix data, double eps, int type, int bucketSize,
    int splitRule, int shrinkRule, double approx) {

  // k-d tree uses squared distances
  double eps2 = eps * eps;

  int nrow = data.nrow();
  int ncol = data.ncol();

  ANNPoints dataPts(nrow, ncol);
  for (int i = 0; i < nrow; i++)
    for (int j = 0; j < ncol; j++)
      (dataPts[i])[j] = data(i, j);

  std::unique_ptr<ANNpointSet> kdTree = make_ann_tree(dataPts.get(), nrow,
    ncol, type, bucketSize, splitRule, shrinkRule);

  IntegerVector cluster(nrow, 0);
  std::vector<int> leaders;

  for (int i = 0; i < nrow; i++) {
    if (!(i % 100)) Rcpp::checkUserInterrupt();

    if (cluster[i] != 0) continue;

    // i is a new leader (cluster ids start at 1)
    leaders.push_back(i + 1);
    int id = leaders.size();

    // the neighborhood contains i itself (self-match)
    std::vector<int> N = regionQuery(i, dataPts.get(), kdTree.get(), eps2, approx);
    for (std::size_t k = 0; k < N.size(); k++)
      if (cluster[N[k]] == 0) cluster[N[k]] = id;

    // make sure the leader is always in its own cluster even if an
    // approximate search missed the self-match
    cluster[i] = id;
  }

  return List::create(
    _["cluster"] = cluster,
    _["leaders"] = wrap(leaders)
  );
}
