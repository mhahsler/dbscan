#######################################################################
# dbscan - Density Based Clustering of Applications with Noise
#          and Related Algorithms
# Copyright (C) 2026 Michael Hahsler

# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 3 of the License, or
# any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

#' Leader Clustering
#'
#' Fast implementation of the leader clustering algorithm (Hartigan, 1975)
#' using fixed-radius nearest neighbor search.
#'
#' The leader algorithm makes a single pass over the data in the order of the
#' rows of `x`. A point that is not within `eps` of an existing leader becomes
#' a new leader and starts a new cluster. Every other point is assigned to the
#' first leader that is within `eps`. The algorithm is very fast, but the
#' result depends on the order of the points.
#'
#' This implementation uses the fixed-radius nearest neighbor search described
#' in [frNN()]: Each new leader claims all of the not yet assigned points in its
#' `eps`-neighborhood with a single range query. This gives exactly the same
#' result as the classic algorithm, but only one query per leader (not per
#' point) is needed and no neighbor lists are stored, so memory use is
#' linear in the number of points.
#'
#' Every point is assigned to a cluster, so there are no noise points. A
#' cluster contains the points within `eps` of its leader, so the points in a
#' cluster can be up to `2 * eps` apart. Euclidean distances are used.
#'
#' ## Predicting cluster membership
#'
#' `predict()` assigns new points to the cluster of the nearest leader
#' within a distance of `eps`. New points that are farther than `eps` from all
#' leaders are not covered by the clustering and are assigned to cluster 0.
#' Note that the original algorithm assigns a point to the *first* leader within
#' `eps`, while `predict()` uses the *nearest* leader. These can differ for
#' points that are close to several leaders.
#'
#' @family clustering functions
#' @aliases leader
#'
#' @param x a data matrix or a data.frame with numeric columns. The rows are
#'   processed in the given order.
#' @param eps the radius of the neighborhood of a leader (a finite,
#'   non-negative number).
#' @param ... further arguments for the nearest neighbor search: `search`
#'   (`"kdtree"`, `"linear"` or `"bdtree"`), `bucketSize`, `splitRule`,
#'   `shrinkRule` and `approx`. See [frNN()] for details. Searching with
#'   precomputed distances (`search = "dist"`) is not supported.
#' @param object a `leader` clustering object.
#' @param data the data set used to create the clustering object.
#' @param newdata new data points for which the cluster membership should be
#'   predicted. If `NULL`, the cluster assignment of `data` is returned.
#'
#' @returns `leader()` returns an object of class `leader` with the following
#' components:
#' \item{cluster }{an integer vector with the cluster id of each point in `x`.
#'   Cluster `k` is the cluster of the `k`-th leader.}
#' \item{leaders }{the row numbers of the leaders in `x`, in the order in which
#'   they were found.}
#' \item{eps }{the radius that was used.}
#' \item{metric }{the distance metric (`"euclidean"`).}
#'
#' `predict()` returns an integer vector with the cluster id for each row of
#' `newdata` (0 if no leader is within `eps`).
#'
#' @author Michael Hahsler
#'
#' @references
#' Hartigan, John A. (1975). _Clustering Algorithms._ John Wiley & Sons,
#' New York.
#'
#' @seealso [frNN()], [dbscan()]
#' @keywords model clustering
#'
#' @examples
#' data(moons)
#'
#' res <- leader(moons, eps = .2)
#' res
#'
#' plot(moons, col = res$cluster, pch = 16, cex = .5)
#' points(moons[res$leaders, ], pch = 3, cex = 2, lwd = 2)
#'
#' ## the result depends on the order of the points
#' set.seed(1)
#' res2 <- leader(moons[sample(nrow(moons)), ], eps = .2)
#' c(ncluster(res), ncluster(res2))
#'
#' ## assign new points to the nearest leader (0 means no leader within eps)
#' newdata <- rbind(c(0, 0), c(1, 0.5), c(5, 5))
#' predict(res, newdata, data = moons)
#' @export
leader <- function(x, eps, ...) {
  eps <- .validate_nonnegative_scalar(eps, "eps")

  extra <- list(...)
  args <- c("search", "bucketSize", "splitRule", "shrinkRule", "approx")
  m <- pmatch(names(extra), args)
  if (length(extra) && (is.null(names(extra)) || anyNA(m)))
    stop("Unknown parameter: ",
      toString(names(extra)[is.na(m) | names(extra) == ""]), call. = FALSE)
  names(extra) <- args[m]

  search <- .parse_search(extra$search %||% "kdtree")
  if (search == 3L)
    stop("leader() does not support search = \"dist\".", call. = FALSE)
  splitRule <- .parse_splitRule(extra$splitRule %||% "suggest")
  shrinkRule <- .parse_shrinkRule(extra$shrinkRule %||% "suggest")
  bucketSize <- .validate_bucket_size(extra$bucketSize %||% 10L)
  approx <- .validate_nonnegative_scalar(extra$approx %||% 0, "approx")

  x <- .as_finite_numeric_matrix(x)

  ret <- leader_int(
    x,
    as.double(eps),
    as.integer(search),
    as.integer(bucketSize),
    as.integer(splitRule),
    as.integer(shrinkRule),
    as.double(approx)
  )

  structure(
    list(
      cluster = ret$cluster,
      leaders = ret$leaders,
      eps = eps,
      metric = "euclidean"
    ),
    class = "leader"
  )
}

#' @export
print.leader <- function(x, ...) {
  writeLines(c(
    paste0("Leader clustering for ", nobs(x), " objects."),
    paste0("Parameters: eps = ", x$eps),
    paste0("Using ", x$metric, " distances."),
    paste0("The clustering contains ", ncluster(x), " cluster(s).")
  ))

  print(table(x$cluster))
  cat("\n")

  writeLines(strwrap(paste0("Available fields: ", toString(names(x))),
    exdent = 18))
}

#' @export
nobs.leader <- function(object, ...) length(object$cluster)

#' @rdname leader
#' @export
predict.leader <- function(object, newdata, data, ...) {
  if (is.null(newdata))
    return(object$cluster)

  data <- .as_finite_numeric_matrix(data, "data")
  newdata <- .as_finite_numeric_matrix(newdata, "newdata")

  # only the leaders are used: all other points are masked as noise (0), which
  # .predict_frNN() ignores.
  is_leader <- seq_along(object$cluster) %in% object$leaders
  .predict_frNN(newdata, data, ifelse(is_leader, object$cluster, 0L),
    object$eps, ...)
}
