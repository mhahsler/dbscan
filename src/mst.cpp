//----------------------------------------------------------------------
//              R interface to dbscan using the ANN library
//----------------------------------------------------------------------
// Copyright (c) 2015 Michael Hahsler, Matt Piekenbrock. All Rights Reserved.
//
// This software is provided under the provisions of the
// GNU General Public License (GPL) Version 3 or later
// (see: http://www.gnu.org/licenses/gpl-3.0.en.html)

#include "mst.h"

// coreFromDist indexes through the a dist vector to retrieve the core distance;
// this might be useful in some situations. For example, you can get the core distance
// from only a dist object, without needing the original data. In experimentation, the
// kNNdist ended up being faster than this.
//
// // [[Rcpp::export]]
// NumericVector coreFromDist(const NumericVector dist, const int n, const int minPts){
//   NumericVector core_dist = NumericVector(n);
//   NumericVector row_dist = NumericVector(n - 1);
//   for (R_xlen_t i = 0; i < n; ++i){
//     for (R_xlen_t j = 0; j < n; ++j){
//       if (i == j) continue;
//       R_xlen_t index = LT_POS0(n, j, i)
//       row_dist.at(j > i ? j  - 1 : j) = dist.at(index);
//     }
//     std::sort(row_dist.begin(), row_dist.end());
//     core_dist[i] = row_dist.at(minPts-2); // one for 0-based indexes, one for inclusive minPts condition
//   }
//   return(core_dist);
// }


// Position in a dist object (lower triangle vector) of the pair (i, j) with n objects.
// Used to test the LT_POS0/LT_POS1 macros for long dist objects.
// [[Rcpp::export(rng = false)]]
NumericVector lt_pos_cpp(const double n, const IntegerVector i, const IntegerVector j,
                         const bool one_based) {
  if (i.length() != j.length()) stop("i and j need to have the same length.");
  const R_xlen_t nn = (R_xlen_t) n;
  NumericVector res(i.length());
  for (R_xlen_t k = 0; k < i.length(); ++k)
    res[k] = (double) (one_based ? LT_POS1(nn, i[k], j[k]) : LT_POS0(nn, i[k], j[k]));
  return res;
}

// Prim's Algorithm
// this implementation for dense dist objects avoids the use of a min-heap.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix mst_dist_cpp(const NumericVector x_dist, const R_xlen_t n) {
  if (n < 1)
    stop("x needs to contain at least 1 object.");
  if (x_dist.length() != n * (n - 1) / 2)
    stop("the length of the dist object does not match n.");

  Rcpp::NumericMatrix mst = NumericMatrix(n - 1, 3);
  colnames(mst) = CharacterVector::create("from", "to", "weight");

  // vector to store the parent of vertex
  std::vector<R_xlen_t> parent(n);
  std::vector<double> weight(n, INFINITY);
  std::vector<bool> visited(n, false);
  // order in which Prim's algorithm adds the nodes (1-based; attribute "order")
  std::vector<int> visit_order;
  visit_order.reserve(n);

  // first node is always the root of MST.
  parent[0] = -1;
  weight[0] = 0;

  R_xlen_t next_node = 0;
  double next_weight;
  R_xlen_t node;

  while (next_node >= 0) {
    node = next_node;
    next_node = -1;
    next_weight = INFINITY;

    visited[node] = true;
    visit_order.push_back(node + 1);
    if (node > 0) {
      mst(node-1, 1) = parent[node] +1;
      mst(node-1, 0) = node + 1;
      mst(node-1, 2) = weight[node];
    }

    for (R_xlen_t i = 1; i < n; i++) { // 0 is always the first node
      if (visited[i] || node == i) continue;

      double the_weight = x_dist[LT_POS0(n, node, i)];
      if (the_weight < weight[i]) {
        weight[i] = the_weight;
        parent[i] = node;
      }

      // find minimum weight node
      if (weight[i] < next_weight) {
        next_weight = weight[i];
        next_node = i;
      }

    }
  }

  mst.attr("order") = IntegerVector(visit_order.begin(), visit_order.end());

  return(mst);
}

// Prim's Algorithm on a square (possibly asymmetric) distance matrix.
// x(p, o) is the weight of reaching object o from the object p already in the
// tree (row = object being processed), as in OPTICS. Nothing is symmetrized.
// Same tie-breaking as mst_dist_cpp(): the lowest index wins.
// Returns the MST as a matrix with columns from, to, weight; the attribute
// "order" contains the order in which the objects were added (1-based).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix mst_matrix_cpp(const NumericMatrix x) {
  const R_xlen_t n = x.nrow();
  if (n < 2)
    stop("x needs to contain at least 2 objects.");
  if (x.ncol() != n)
    stop("x needs to be a square matrix.");

  Rcpp::NumericMatrix mst = NumericMatrix(n - 1, 3);
  colnames(mst) = CharacterVector::create("from", "to", "weight");

  std::vector<R_xlen_t> parent(n, -1);
  std::vector<double> weight(n, INFINITY);
  std::vector<bool> visited(n, false);
  std::vector<int> visit_order;
  visit_order.reserve(n);

  weight[0] = 0;
  R_xlen_t next_node = 0;

  while (next_node >= 0) {
    const R_xlen_t node = next_node;
    next_node = -1;
    double next_weight = INFINITY;

    visited[node] = true;
    visit_order.push_back(node + 1);
    if (node > 0) {
      mst(node - 1, 0) = node + 1;
      mst(node - 1, 1) = parent[node] + 1;
      mst(node - 1, 2) = weight[node];
    }

    for (R_xlen_t i = 1; i < n; i++) {
      if (visited[i]) continue;

      const double the_weight = x(node, i);
      if (the_weight < weight[i]) {
        weight[i] = the_weight;
        parent[i] = node;
      }
      if (weight[i] < next_weight) {
        next_weight = weight[i];
        next_node = i;
      }
    }

    if ((node & 0xFFF) == 0) checkUserInterrupt();
  }

  mst.attr("order") = IntegerVector(visit_order.begin(), visit_order.end());
  return mst;
}

// Prim's Algorithm on the mutual reachability graph computed from the data.
// Same algorithm (and tie-breaking) as mst_dist_cpp(), but the Euclidean distances are
// computed on the fly and mrd(a, b) = max(coredist(a), coredist(b), d(a, b)) is
// evaluated when needed. No distance matrix is stored, so memory use is O(n * d)
// instead of O(n^2).
//
// Input:
// * x: numeric data matrix (n x d) with finite values
// * coredist: core distances (length n)
//
// Returns: the MST as a matrix with columns from, to, weight (as in mst_dist_cpp()).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix mst_mrd(const NumericMatrix x, const NumericVector coredist) {
  const R_xlen_t n = x.nrow();
  const R_xlen_t d = x.ncol();

  if (n < 2)
    stop("x needs to contain at least 2 objects.");
  if (coredist.length() != n)
    stop("coredist needs to have one value for each row of x.");

  // row-major copy of the data (O(n*d)) for cache-friendly access to a point
  std::vector<double> pts(n * d);
  for (R_xlen_t j = 0; j < d; ++j)
    for (R_xlen_t i = 0; i < n; ++i)
      pts[i * d + j] = x(i, j);

  Rcpp::NumericMatrix mst = NumericMatrix(n - 1, 3);
  colnames(mst) = CharacterVector::create("from", "to", "weight");

  std::vector<R_xlen_t> parent(n);
  std::vector<double> weight(n, INFINITY);
  std::vector<bool> visited(n, false);
  std::vector<int> visit_order;  // order in which nodes are added (1-based)
  visit_order.reserve(n);

  parent[0] = -1;
  weight[0] = 0;

  R_xlen_t next_node = 0;
  double next_weight;
  R_xlen_t node;

  while (next_node >= 0) {
    node = next_node;
    next_node = -1;
    next_weight = INFINITY;

    visited[node] = true;
    visit_order.push_back(node + 1);
    if (node > 0) {
      mst(node - 1, 1) = parent[node] + 1;
      mst(node - 1, 0) = node + 1;
      mst(node - 1, 2) = weight[node];
    }

    const double *pn = &pts[node * d];
    const double cn = coredist[node];

    for (R_xlen_t i = 1; i < n; i++) { // 0 is always the first node
      if (visited[i] || node == i) continue;

      // Euclidean distance (same accumulation order as stats::dist)
      const double *pi = &pts[i * d];
      double sum = 0.0;
      for (R_xlen_t j = 0; j < d; ++j) {
        double diff = pn[j] - pi[j];
        sum += diff * diff;
      }
      double the_weight = std::max(std::sqrt(sum), std::max(cn, (double)coredist[i]));

      if (the_weight < weight[i]) {
        weight[i] = the_weight;
        parent[i] = node;
      }

      if (weight[i] < next_weight) {
        next_weight = weight[i];
        next_node = i;
      }
    }

    if ((node & 0xFFF) == 0) checkUserInterrupt();
  }

  mst.attr("order") = IntegerVector(visit_order.begin(), visit_order.end());

  return(mst);
}

//
// // [[Rcpp::export]]
// IntegerVector order_(NumericVector x) {
//   if (is_true(any(duplicated(x)))) {
//     Rf_warning("There are duplicates in 'x'; order not guaranteed to match that of R's base::order");
//   }
//   NumericVector sorted = clone(x).sort();
//   return match(sorted, x);
// }


// Single link hierarchical clustering
// used by GLOSH.R and hdbscan.R

// Leaf order of the dendrogram (depth-first, left before right). Iterative so that
// chain-like trees (common for single linkage) cannot overflow the call stack.
IntegerVector extractOrder(const IntegerMatrix& merge){
  const int n = merge.nrow() + 1;
  IntegerVector order = IntegerVector(n);
  int ind = 0;

  // stack of merge entries: negative = singleton, positive = row (1-based) of merge
  std::vector<int> stack;
  stack.reserve(n);
  stack.push_back(n - 1);
  while (!stack.empty()) {
    int v = stack.back();
    stack.pop_back();
    if (v < 0) {
      order[ind++] = -v;
    } else {
      stack.push_back(merge(v - 1, 1)); // right is visited after left
      stack.push_back(merge(v - 1, 0));
    }
  }
  return order;
}

// [[Rcpp::export(rng = false)]]
List hclustMergeOrder(NumericMatrix mst, IntegerVector o){
  int npoints = mst.nrow() + 1;
  NumericVector dist = mst(_, 2);

  // Extract order, reorder indices
  NumericVector left = mst(_, 0), right = mst(_, 1);
  IntegerVector left_int = as<IntegerVector>(left[o-1]), right_int = as<IntegerVector>(right[o-1]);

  // Union-find over the points. For the component represented by a root, label[root]
  // is its current label in merge: -i for singleton i, or the (1-based) merge step that
  // created it. This makes the conversion O(n * alpha(n)) instead of O(n^2).
  std::vector<int> parent(npoints), rnk(npoints, 0), label(npoints);
  for (int i = 0; i < npoints; ++i) {
    parent[i] = i;
    label[i] = -(i + 1);
  }
  auto find = [&parent](int x) {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]]; // path halving
      x = parent[x];
    }
    return x;
  };

  IntegerMatrix merge = IntegerMatrix(npoints - 1, 2);
  for (int i = 0; i < npoints - 1; ++i) {
    int ra = find(left_int.at(i) - 1), rb = find(right_int.at(i) - 1);
    // The component of the edge's second object (the parent in Prim's algorithm) is
    // put on the left, so the leaf order is the order in which Prim adds the objects.
    merge(i, 0) = label[rb];
    merge(i, 1) = label[ra];
    if (rnk[ra] < rnk[rb]) std::swap(ra, rb);
    parent[rb] = ra;
    if (rnk[ra] == rnk[rb]) ++rnk[ra];
    label[ra] = i + 1;
  }
  //IntegerVector int_labels = seq_len(npoints);
  List res = List::create(
    _["merge"] = merge,
    _["height"] = dist[o-1],
    _["order"] = extractOrder(merge),
    _["labels"] = R_NilValue, //as<StringVector>(int_labels)
    _["method"] = "robust single",
    _["dist.method"] = "unknown"
  );
  res.attr("class") = "hclust";
  return res;
}
