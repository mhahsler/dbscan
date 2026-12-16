#######################################################################
# dbscan - Density Based Clustering of Applications with Noise
#          and Related Algorithms
# Copyright (C) 2015 Michael Hahsler
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

#' Minimum Spanning Tree Hierarchies
#'
#' Computes the minimum spanning tree (MST) of a graph with Prim's algorithm
#' and returns it as a single-linkage hierarchy ([hclust] object).
#'
#' * `mst_hclust()` is a general function that converts a distance object into
#'   its MST and the corresponding single-linkage hierarchy.
#'   [hdbscan()] uses it when it is given a distance object (or
#'   matrix), applied to the mutual reachability distances (see [mrdist()]).
#'   [extractFOSC()] extracts the stable clusters from the resulting hierarchy.
#'   It computes the MST of the complete graph defined by a [dist]
#'   object or by a square distance matrix. A matrix may be **asymmetric**, like
#'   the result of [reachdist()].
#'   The matrix needs finite values and a diagonal of 0.
#'
#' * `mst_mrdist()` computes the MST of the graph of mutual reachability
#'   distances (see [mrdist()]) directly from a data matrix and `minPts`. The
#'   core distances are calculated first (see [coredist()]). The mutual
#'   reachability distances are computed on the fly, so **no complete distance
#'   matrix is created**. This saves memory (\eqn{O(n d)} instead of
#'   \eqn{O(n^2)}) and is used by [hdbscan()] for data matrices. The result is
#'   the same as `mst_hclust(mrdist(x, minPts))`. Only Euclidean distances are
#'   supported.
#'
#' * `mst_dist()` is the previous name of `mst_hclust()` and is deprecated.
#'
#' MSTs are not unique if there are ties in the distances. Many ties are very
#' likely for mutual reachability distances constructed as
#' `mrd(a, b) = max(coredist(a), coredist(b), dist(a, b))`.
#' Ties in this implementation are broken in order of the rows in the
#' input data which is consistent with many other implementations.
#'
#' [extractFOSC()] can be used to extract stable clusters from an MST.
#'
#' @family HDBSCAN functions
#'
#' @param x for `mst_hclust()` a [dist] object or a square numeric matrix
#'   (possibly asymmetric, with a diagonal of 0) with finite distances for at
#'   least two objects. For `mst_mrdist()` a data matrix (or an object that can be
#'   converted to a numeric matrix) with finite values.
#' @param minPts integer; minimum number of points used to calculate the core
#'   distances (see [coredist()]). The default of 5 is a common starting point.
#'   It is not used if `coredist` is specified, but it is stored in the result
#'   if it is given.
#' @param coredist optional vector with the core distance of each point. If
#'   `NULL`, then it is calculated with [coredist()] using `minPts`.
#'
#' @returns an [hclust] object representing the single-linkage hierarchy
#'  of the MST. Note: the rows of the `merge` matrix keep
#'  the order in which the MST was built and are **not** normalized to the
#'  convention documented in [hclust] (singletons before clusters, singletons in
#'  increasing index order, clusters in increasing step order).
#'  The raw order is kept so that cluster ids stay consistent with [hdbscan()],
#'  but code that relies on this convention (e.g., other packages reading `$merge`
#'  directly) may fail or give unexpected results.
#'
#' @examples
#' data("moons")
#'
#' ## MST of a mutual reachability distance matrix
#' d <- mrdist(moons, minPts = 5)
#' hc_mr <- mst_hclust(d)
#' hc_mr
#' plot(hc_mr)
#'
#' ## MST of the mutual reachability graph without creating the distance matrix.
#' hc_mr2 <- mst_mrdist(moons, minPts = 5)
#' plot(hc_mr2)
#'
#' ## Use an asymmetric reachability distance matrix (OPTICS)
#' rd <- reachdist(moons, minPts = 5)
#' hc_rd <- mst_hclust(rd)
#' plot(hc_rd)
#'
#' # same order as OPTICS
#' all.equal(hc_rd$order, optics(moons, minPts = 5)$order)
#' @export
mst_hclust <- function(x) {
  p <- .mst_prim(x)
  m <- p$mst
  hc <- hclustMergeOrder(m, order(m[, 3]))

  hc$labels <- p$labels
  hc$call <- match.call()
  hc$dist.method <- p$method
  return(hc)
}

#' Order in Which Prim's Algorithm Adds Objects to the MST
#'
#' Returns the order in which Prim's algorithm adds the objects to the minimum
#' spanning tree (MST) together with the tree itself, so the MST can be
#' visualized.
#'
#' Prim's algorithm starts with the first object and repeatedly adds the
#' unvisited object that is closest to the tree built so far. This is the same
#' traversal that [mst_hclust()] uses to build the MST and, for the asymmetric
#' matrix returned by [reachdist()], the order used by OPTICS when `eps` is not
#' restricted (see [optics()]). The leaf order (`$order`) of the hierarchies
#' returned by [mst_hclust()] and [mst_mrdist()] is the same order with the
#' first object on the left of the tree.
#'
#' @family HDBSCAN functions
#'
#' @param x a [dist] object or a square numeric matrix (possibly asymmetric,
#'   with a diagonal of 0) with finite distances for at least two objects. A
#'   matrix is not symmetrized. See [mst_hclust()].
#'
#' @returns a list with the components
#'   \item{order}{integer vector with the objects in the order in which they were added to
#'     the MST. The first object is always 1.}
#'   \item{mst}{numeric matrix with the columns `from`, `to` and `weight` and one
#'     row for each of the \eqn{n-1} edges of the MST. Row `k` is the edge that
#'     connected object `order[k + 1]` (`from`) to the tree (`to` is its
#'     parent, i.e., an object that was already in the tree).}
#'   \item{labels}{the labels of the objects (if `x` has any).}
#'
#' @seealso [mst_hclust()], [optics()]
#' @examples
#' data("moons")
#' x <- moons[1:100, ]
#' o <- mst_order(reachdist(x, minPts = 5))
#' head(o$order)
#' head(o$mst)
#'
#' ## visualize the MST and the order in which the objects were added
#' plot(x, col = "gray", pch = 19)
#' segments(x[o$mst[, "from"], 1], x[o$mst[, "from"], 2],
#'          x[o$mst[, "to"], 1], x[o$mst[, "to"], 2])
#' text(x[o$order[1:10], ], labels = 1:10, pos = 3, col = "red")
#'
#' ## Relationship to OPTICS: OPTICS with an unrestricted eps visits the objects
#' ## in the order in which Prim's algorithm adds them to the MST of the
#' ## asymmetric reachability distances max(coredist(p), d(p, o)) (see
#' ## reachdist()). The reachability distance of an object is the weight of
#' ## the MST edge that connected it.
#' o <- mst_order(reachdist(x, minPts = 5))
#' optics_res <- optics(x, minPts = 5)
#' all.equal(o$order, optics_res$order)
#'
#' ## The reachability plot shows the MST edge weights in this order.
#' plot(optics_res)
#' @export
mst_order <- function(x) {
  p <- .mst_prim(x)
  ord <- attr(p$mst, "order")
  m <- p$mst
  attr(m, "order") <- NULL

  list(
    order = ord,
    # edge that added the k-th object (row node - 1 holds the edge of node)
    mst = m[ord[-1L] - 1L, , drop = FALSE],
    labels = p$labels
  )
}

# Prim's algorithm on a dist object or a square (possibly asymmetric) distance
# matrix. A matrix is used as is: x[p, o] is the weight of reaching o from p
# (nothing is symmetrized). Returns the MST (with attribute "order"), the labels
# and the distance method.
.mst_prim <- function(x) {
  if (is.matrix(x)) {
    .check_distance_matrix(x)
    return(list(mst = mst_matrix_cpp(x),
                labels = rownames(x),
                method = NULL))
  }

  .check_dist(x)
  n <- attr(x, "Size")
  if (n < 2L)
    stop("x needs to contain at least 2 objects.")
  if (!all(is.finite(x)))
    stop("x needs to contain only finite distances.")

  list(mst = mst_dist_cpp(x, n),
       labels = attr(x, "Labels"),
       method = attr(x, "method"))
}

# Validate a square (possibly asymmetric) distance matrix.
.check_distance_matrix <- function(x) {
  if (!is.numeric(x))
    stop("x needs to be a numeric matrix.")
  if (nrow(x) != ncol(x))
    stop("x needs to be a square matrix, but has dimensions ",
         nrow(x), " x ", ncol(x), ".")
  if (nrow(x) < 2L)
    stop("x needs to contain at least 2 objects.")
  if (!all(is.finite(x)))
    stop("x needs to contain only finite distances.")
  if (any(diag(x) != 0))
    stop("The diagonal of the distance matrix x needs to be 0.")
  invisible(x)
}

#' @rdname mst_hclust
#' @export
mst_mrdist <- function(x, minPts = 5, coredist = NULL) {
  # minPts is only stored in the result if it is used or specified
  store_minPts <- is.null(coredist) || !missing(minPts)
  if (store_minPts)
    minPts <- .validate_integer_scalar(minPts, "minPts", min = 2)
  x <- .as_finite_numeric_matrix(x)
  if (nrow(x) < 2L)
    stop("x needs to contain at least 2 objects.")

  if (is.null(coredist))
    coredist <- coredist(x, minPts)
  else if (length(coredist) != nrow(x))
    stop("coredist needs to have one value for each row of x.")

  m <- mst_mrd(x, coredist)
  hc <- hclustMergeOrder(m, order(m[, 3]))

  hc$labels <- rownames(x)
  hc$call <- match.call()
  hc$dist.method <- "mutual reachability (euclidean)"
  if (store_minPts)
    hc$minPts <- minPts
  return(hc)
}

#' @rdname mst_hclust
#' @export
mst_dist <- function(x) {
  .Deprecated("mst_hclust")
  hc <- mst_hclust(x)
  hc$call <- match.call()
  hc
}
