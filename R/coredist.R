#' Core, Reachability, and Mutual Reachability Distances
#'
#' Calculate the core distance of each point and the pairwise reachability
#' and mutual reachability distances derived from it. These distances are the
#' basis of [optics()] and [hdbscan()].
#'
#' The three distances are related as follows:
#'
#' * `coredist()`: The core distance is defined for each point as
#' the distance to its (`minPts - 1`)-th nearest neighbor (`minPts` includes
#' the point itself). It is a density estimate where larger values for `minPts`
#' lead to larger and smoother estimates. The core distance is
#' calculated using [kNNdist()] with `k = minPts - 1`.
#' For matrix data, a fast k-d tree based on Euclidean distance is used.
#' Additional parameters to `coredist()` are passed on to [kNNdist()].
#'
#' * `reachdist()`: The reachability distance used by [OPTICS][optics] to
#' reach the point `o` from the point `p` is
#' `rd(p, o) = max(coredist(p), d(p, o))`.
#' Since `rd(p, o)` is in general not equal to `rd(o, p)`, the result is an
#' asymmetric **matrix** and not a [dist] object. [mst_hclust()] accepts this
#' matrix directly and symmetrizes it with the maximum, which gives the
#' mutual reachability distance.
#'
#' * `mrdist()`: The mutual reachability distance used by [HDBSCAN][hdbscan] is
#' defined between two points as
#' `mrd(a, b) = max(coredist(a), coredist(b), dist(a, b))`.
#' It is symmetric (a [dist] object is returned) and has the effect of
#' increasing distances in low density areas, separating clusters better.
#'
#' To use non-Euclidean distances, call these functions with a precomputed
#' distance matrix.
#'
#' **Note:** OPTICS and HDBSCAN do not need these distance matrices. They
#' calculate the distances on the fly (see also [mst_mrdist()] for HDBSCAN),
#' which needs much less memory. `reachdist()` and `mrdist()` need
#' \eqn{O(n^2)} memory and are provided for inspection, teaching, and use with
#' other algorithms on small to medium-sized data sets.
#'
#' @name coredist
#' @aliases coredist reachdist mrdist
#' @family HDBSCAN functions
#' @family clustering functions
#'
#' @param x a data matrix (Euclidean distances are used) or a [dist] object
#'   calculated with an arbitrary distance metric.
#' @param minPts integer; the core distance of a point is the distance to its
#'   (`minPts - 1`)-th nearest neighbor (`minPts` includes the point itself),
#'   as in [optics()] and [hdbscan()]. It can be omitted for `reachdist()`,
#'   `mrdist()`, and [mst_mrdist()] if `coredist` is specified.
#' @param coredist numeric vector with precomputed core distances (optional),
#'   one for each point in `x`.
#' @param ... additional arguments are passed on to [kNNdist()].
#'
#' @return
#' `coredist()` returns a vector with the core distance for each data point.
#'
#' `reachdist()` returns a square, asymmetric numeric matrix with the
#' reachability distance `rd(p, o)` from the point in row `p` to the point in
#' column `o`. The diagonal is 0.
#'
#' `mrdist()` returns a [dist] object containing pairwise mutual reachability
#' distances.
#'
#' @seealso [optics()], [hdbscan()], [reachability], [mst_hclust()], and
#'   [mst_mrdist()].
#' @references
#' Ankerst, M., M. M. Breunig, H.-P. Kriegel, J. Sander (1999). OPTICS:
#' Ordering Points To Identify the Clustering Structure. _ACM SIGMOD
#' international conference on Management of data._ ACM Press. pp. 49--60.
#'
#' Campello, R. J. G. B., D. Moulavi, J. Sander (2013). Density-Based Clustering
#' Based on Hierarchical Density Estimates. _Pacific-Asia Conference on
#' Knowledge Discovery and Data Mining_, Springer, pp. 160--172.
#' \doi{10.1007/978-3-642-37456-2_14}
#'
#' @examples
#' data(moons)
#' x <- moons[1:6, ]
#'
#' ## core distance: distance to the (minPts - 1)-th nearest neighbor
#' cd <- coredist(x, minPts = 3)
#' cd
#'
#' ## reachability distances are not symmetric (OPTICS)
#' rd <- reachdist(x, minPts = 3)
#' rd
#' isSymmetric(rd)
#'
#' ## mutual reachability distances are symmetric (HDBSCAN)
#' mrd <- mrdist(x, minPts = 3)
#' mrd
#'
#' ## precomputed core distances can be reused
#' all.equal(mrdist(x, coredist = cd), mrd)
NULL

#' @rdname coredist
#' @export
coredist <- function(x, minPts, ...)
  kNNdist(x, k = minPts - 1, ...)

#' @rdname coredist
#' @export
mrdist <- function(x, minPts, coredist = NULL) {
  if (is.null(coredist)) {
    if (missing(minPts))
      stop("minPts is required if coredist is not specified.")
    minPts <- .validate_integer_scalar(minPts, "minPts", min = 2)
  }

  if (inherits(x, "dist")) {
    .check_dist(x)
    x_dist <- x
  } else {
    x_dist <- dist(x,
                   method = "euclidean",
                   diag = FALSE,
                   upper = FALSE)
  }

  coredist <- coredist %||% coredist(x, minPts)

  # mr_dist <- as.vector(pmax(as.dist(outer(coredist, coredist, pmax)), x_dist))
  # much faster in C++
  mr_dist <- mrd(x_dist, coredist)
  class(mr_dist) <- "dist"
  attr(mr_dist, "Size") <- attr(x_dist, "Size")
  attr(mr_dist, "Labels") <- attr(x_dist, "Labels")
  attr(mr_dist, "Diag") <- FALSE
  attr(mr_dist, "Upper") <- FALSE
  attr(mr_dist, "method") <- paste0("mutual reachability (", attr(x_dist, "method"), ")")
  mr_dist
}

#' @rdname coredist
#' @export
reachdist <- function(x, minPts, coredist = NULL) {
  if (is.null(coredist)) {
    if (missing(minPts))
      stop("minPts is required if coredist is not specified.")
    minPts <- .validate_integer_scalar(minPts, "minPts", min = 2)
  }

  if (inherits(x, "dist")) {
    .check_dist(x)
    d <- as.matrix(x)
  } else {
    d <- as.matrix(dist(.as_finite_numeric_matrix(x), method = "euclidean"))
  }

  coredist <- coredist %||% kNNdist(x, k = minPts - 1L)
  if (length(coredist) != nrow(d))
    stop("coredist needs to contain one value for each point in x.")

  # rd(p, o) = max(coredist(p), d(p, o)): row p is the point being processed.
  rd <- pmax(d, matrix(coredist, nrow = nrow(d), ncol = ncol(d), byrow = FALSE))
  diag(rd) <- 0
  dimnames(rd) <- dimnames(d)
  rd
}
