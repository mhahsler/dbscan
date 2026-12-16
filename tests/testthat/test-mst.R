test_that("mst_dist", {
  set.seed(1234)
  x <- cbind(rnorm(60), rnorm(60))
  rownames(x) <- paste0("p", 1:60)
  d <- dist(x)

  hc <- mst_hclust(d)
  ref <- hclust(d, method = "single")

  expect_s3_class(hc, "hclust")
  expect_equal(hc$height, ref$height)
  expect_equal(hc$labels, ref$labels)
  expect_equal(hc$method, "robust single")
  expect_equal(hc$dist.method, "euclidean")
  expect_false(is.unsorted(hc$height))
  expect_equal(sort(hc$order), 1:60)

  # same hierarchy as hclust (continuous data: no ties)
  for (k in c(1, 2, 5, 20, 60))
    expect_equal(cutree(hc, k), cutree(ref, k))

  # merge matrix passes the base R validity checks used by as.dendrogram
  expect_no_error(dend <- as.dendrogram(hc))
  expect_equal(nobs(dend), 60)
  expect_setequal(labels(dend), rownames(x))
  grDevices::pdf(NULL)  # avoid creating Rplots.pdf
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(hc))

  # merge rows keep the MST order and are not normalized to the hclust
  # convention, but the hierarchy is valid: every observation and every merge
  # step is used exactly once.
  mg <- hc$merge
  expect_equal(sort(-mg[mg < 0]), 1:60)
  expect_equal(sort(mg[mg > 0]), 1:58)
  # clusters are only merged after they were created
  expect_true(all(mg[mg > 0] < row(mg)[mg > 0]))

  # smallest case and invalid input
  expect_setequal(mst_hclust(dist(c(0, 3)))$merge, c(-1L, -2L))
  expect_error(mst_hclust(dist(1)))
  d_na <- d
  d_na[3] <- NA
  expect_error(mst_hclust(d_na), "finite")
})

test_that("mrdist keeps labels", {
  set.seed(1234)
  x <- cbind(rnorm(30), rnorm(30))
  rownames(x) <- paste0("p", 1:30)

  expect_equal(attr(mrdist(x, minPts = 3), "Labels"), rownames(x))
  expect_equal(attr(mrdist(dist(x), minPts = 3), "Labels"), rownames(x))
  expect_equal(labels(mrdist(x, minPts = 3)), rownames(x))
  expect_equal(mst_hclust(mrdist(x, minPts = 3))$labels, rownames(x))

  # no labels stay NULL
  expect_null(attr(mrdist(unname(x), minPts = 3), "Labels"))
})

test_that("extractFOSC cluster_selection_epsilon", {
  data("moons")
  for (eps in c(0, 0.2, 1)) {
    h <- hdbscan(moons, minPts = 5, cluster_selection_epsilon = eps)
    cl <- extractFOSC(mrdist(moons, 5) |> mst_hclust(), minPts = 5,
                      cluster_selection_epsilon = eps)$cluster
    # same partition (cluster ids may differ)
    expect_equal(nrow(unique(cbind(h$cluster, cl))), length(unique(h$cluster)))
    expect_equal(length(unique(h$cluster)), length(unique(cl)))
    expect_equal(extractFOSC(h, cluster_selection_epsilon = eps)$cluster, cl)
  }
  # default unchanged
  h <- hdbscan(moons, minPts = 5)
  expect_equal(extractFOSC(h)$cluster, extractFOSC(h, cluster_selection_epsilon = 0)$cluster)
  expect_error(extractFOSC(h, cluster_selection_epsilon = -1), "cluster_selection_epsilon")
  expect_error(extractFOSC(h, cluster_selection_epsilon = c(1, 2)), "cluster_selection_epsilon")
})

test_that("C++ mst_mrd matches mst_dist_cpp", {
  set.seed(1234)
  for (n in c(2, 3, 10, 60)) {
    x <- cbind(rnorm(n), rnorm(n), rnorm(n))
    rownames(x) <- paste0("p", seq_len(n))
    cd <- if (n > 3) coredist(x, 3) else runif(n)
    m1 <- dbscan:::mst_dist_cpp(mrdist(x, minPts = 2, coredist = cd), n)
    m2 <- dbscan:::mst_mrd(x, cd)
    expect_equal(m2, m1)
  }

  # ties (duplicated points) give the same tree
  x <- rbind(matrix(0, 5, 2), matrix(1, 5, 2), c(5, 5))
  cd <- rep(0.5, nrow(x))
  expect_equal(dbscan:::mst_mrd(x, cd),
               dbscan:::mst_dist_cpp(mrdist(x, minPts = 2, coredist = cd), nrow(x)))

  expect_error(dbscan:::mst_mrd(x[1, , drop = FALSE], 1), "at least 2")
  expect_error(dbscan:::mst_mrd(x, 1:3), "coredist")
})

test_that("hdbscan with data and dist input gives the same result", {
  data("moons")
  h1 <- hdbscan(moons, minPts = 5)
  h2 <- hdbscan(dist(moons), minPts = 5)
  expect_equal(h1$cluster, h2$cluster)
  expect_equal(h1$hc$merge, h2$hc$merge)
  expect_equal(h1$hc$height, h2$hc$height)
  expect_equal(h1$outlier_scores, h2$outlier_scores)
  expect_s3_class(h1$hc, "hclust")

  x <- as.matrix(moons)
  rownames(x) <- paste0("p", seq_len(nrow(x)))
  expect_equal(hdbscan(x, minPts = 5)$hc$labels, rownames(x))
})

test_that("mst_mrdist", {
  set.seed(1234)
  x <- cbind(rnorm(50), rnorm(50))
  rownames(x) <- paste0("p", 1:50)

  hc <- mst_mrdist(x, minPts = 4)
  ref <- mst_hclust(mrdist(x, minPts = 4))
  expect_s3_class(hc, "hclust")
  expect_equal(hc$merge, ref$merge)
  expect_equal(hc$height, ref$height)
  expect_equal(hc$order, ref$order)
  expect_equal(hc$labels, rownames(x))
  expect_equal(hc$minPts, 4L)
  expect_equal(hc$dist.method, "mutual reachability (euclidean)")

  # given core distances and data frames
  cd <- coredist(x, 4)
  expect_equal(mst_mrdist(x, 4, coredist = cd)$merge, hc$merge)
  expect_equal(mst_mrdist(as.data.frame(x), 4)$merge, hc$merge)

  # works with extractFOSC
  expect_equal(extractFOSC(hc)$cluster, extractFOSC(ref, minPts = 4)$cluster)

  expect_error(mst_mrdist(x, minPts = 1))
  expect_error(mst_mrdist(x[1, , drop = FALSE], minPts = 2), "at least 2")
  expect_error(mst_mrdist(x, 4, coredist = 1:3), "coredist")
  x_na <- x; x_na[1, 1] <- NA
  expect_error(mst_mrdist(x_na, 4))
})

test_that("minPts is optional if coredist is given", {
  set.seed(1234)
  x <- cbind(rnorm(40), rnorm(40))
  cd <- coredist(x, 4)

  expect_equal(mrdist(x, coredist = cd), mrdist(x, minPts = 4, coredist = cd))
  expect_equal(mrdist(dist(x), coredist = cd), mrdist(x, minPts = 4, coredist = cd),
               ignore_attr = "call")
  expect_equal(mrdist(x), mrdist(x, minPts = 5))  # default minPts
  expect_error(mrdist(x, minPts = 1))

  hc <- mst_mrdist(x, coredist = cd)
  expect_equal(hc$merge, mst_mrdist(x, 4, coredist = cd)$merge)
  expect_null(hc$minPts)
  expect_equal(mst_mrdist(x, 4, coredist = cd)$minPts, 4L)
  expect_equal(mst_mrdist(x)$merge, mst_mrdist(x, minPts = 5)$merge)  # default minPts
  expect_equal(mst_mrdist(x)$minPts, 5L)
  expect_error(mst_mrdist(x, minPts = 1, coredist = cd))
})

test_that("lower-triangle index does not overflow for long dist objects", {
  # closed form in double arithmetic (exact below 2^53)
  pos0 <- function(n, i, j) {
    n <- as.double(n)
    a <- as.double(pmin(i, j)); b <- as.double(pmax(i, j))
    n * a - (a + 1) * a / 2 + b - a - 1
  }
  n <- 100000L
  i <- c(0L, 5L, 46340L, 46341L, 50000L, 70000L, 99998L)
  j <- c(1L, 99999L, 46341L, 46342L, 99999L, 60000L, 99999L)

  expect_equal(dbscan:::lt_pos_cpp(n, i, j, FALSE), pos0(n, i, j))
  expect_equal(dbscan:::lt_pos_cpp(n, j, i, FALSE), pos0(n, i, j))
  expect_equal(dbscan:::lt_pos_cpp(n, i + 1L, j + 1L, TRUE), pos0(n, i, j))

  # last element of the dist vector
  expect_equal(dbscan:::lt_pos_cpp(n, n - 2L, n - 1L, FALSE), as.double(n) * (n - 1) / 2 - 1)

  # agrees with stats::dist for a small object
  d <- dist(matrix(rnorm(40), ncol = 2))
  m <- as.matrix(d)
  ii <- c(1L, 3L, 7L, 20L); jj <- c(2L, 9L, 20L, 4L)
  expect_equal(unclass(d)[dbscan:::lt_pos_cpp(20L, ii - 1L, jj - 1L, FALSE) + 1],
               m[cbind(ii, jj)])
})

test_that("mst_dist checks the size of the dist object", {
  d <- dist(matrix(rnorm(20), ncol = 2))
  expect_error(dbscan:::mst_dist_cpp(unclass(d), 11), "does not match")
})

test_that("dist_subset works", {
  set.seed(1)
  d <- dist(matrix(rnorm(60), ncol = 2))
  idx <- c(2L, 5L, 11L, 30L)
  expect_equal(as.vector(dbscan:::dist_subset(d, idx)),
               as.vector(as.dist(as.matrix(d)[idx, idx])))
})

test_that("mst_hclust works on distance matrices", {
  set.seed(1234)
  x <- matrix(rnorm(40), ncol = 2, dimnames = list(letters[1:20], NULL))
  d <- dist(x)

  # symmetric matrix = dist object
  expect_equal(mst_hclust(as.matrix(d))$merge, mst_hclust(d)$merge)
  expect_equal(mst_hclust(as.matrix(d))$height, mst_hclust(d)$height)
  expect_equal(mst_hclust(as.matrix(d))$labels, letters[1:20])

  # an asymmetric matrix is not symmetrized: x[p, o] is the weight of reaching
  # o from p, so the result is the OPTICS order and reachability
  rd <- reachdist(x, minPts = 4)
  expect_false(isSymmetric(rd))
  hc <- mst_hclust(rd)
  expect_s3_class(hc, "hclust")
  expect_equal(sort(hc$order), 1:20)
  res <- optics(x, minPts = 4)
  o <- mst_order(rd)
  expect_equal(o$order, res$order)
  expect_equal(res$reachdist[o$order[-1]], unname(o$mst[, "weight"]))
  expect_equal(sort(hc$height), sort(unname(o$mst[, "weight"])))
  # differs from the (symmetric) mutual reachability distance
  expect_false(isTRUE(all.equal(hc$height, mst_hclust(mrdist(x, minPts = 4))$height)))
  expect_null(hc$dist.method)

  # invalid matrices
  m <- as.matrix(d)
  expect_error(mst_hclust(m[1:5, ]), "square")
  m_diag <- m
  m_diag[2, 2] <- 1
  expect_error(mst_hclust(m_diag), "diagonal")
  m_na <- m
  m_na[2, 3] <- NA
  expect_error(mst_hclust(m_na), "finite")
  expect_error(mst_hclust(matrix(0, 1, 1)), "at least 2")
  expect_error(mst_hclust(matrix("a", 2, 2)), "numeric")
})

test_that("mst_dist is deprecated", {
  d <- dist(cbind(c(0, 1, 3, 7)))
  expect_warning(hc <- mst_dist(d), "deprecated")
  expect_equal(hc$merge, mst_hclust(d)$merge)
})

# Reference implementation of the previous O(n^2) conversion of an MST into
# merge, height and order (relabels all points at every merge, recursive order).
ref_hclust_merge_order <- function(m, o) {
  n <- nrow(m) + 1L
  left <- m[o, 1]
  right <- m[o, 2]
  labs <- -seq_len(n)
  merge <- matrix(0L, n - 1L, 2L)
  for (i in seq_len(n - 1L)) {
    ll <- labs[left[i]]
    lr <- labs[right[i]]
    # the component of the second endpoint (the parent in Prim's algorithm) is the
    # left child (as in scikit-learn and ELKI)
    merge[i, ] <- c(lr, ll)
    labs[labs == ll | labs == lr] <- i
  }
  visit <- function(v) {
    if (v < 0) return(-v)
    c(visit(merge[v, 1]), visit(merge[v, 2]))
  }
  list(merge = merge, height = unname(m[o, 3]), order = visit(n - 1L))
}

test_that("hclustMergeOrder matches the reference implementation", {
  check <- function(m) {
    o <- order(m[, 3])
    res <- hclustMergeOrder(m, o)
    ref <- ref_hclust_merge_order(m, o)
    expect_identical(res$merge, ref$merge)
    expect_identical(res$height, ref$height)
    expect_identical(res$order, ref$order)
    expect_equal(sort(res$order), seq_len(nrow(m) + 1L))
  }

  set.seed(1234)
  for (n in c(2, 3, 10, 100, 500)) {
    x <- matrix(rnorm(n * 2), ncol = 2)
    check(dbscan:::mst_dist_cpp(dist(x), n))
  }

  # many ties (integer grid)
  x <- as.matrix(expand.grid(1:12, 1:12))
  check(dbscan:::mst_dist_cpp(dist(x), nrow(x)))

  # chain-like tree: every merge adds one point to the same cluster
  n <- 300
  chain <- cbind(from = 2:n, to = 1:(n - 1), weight = as.numeric(1:(n - 1)))
  check(chain)

  # star and shuffled edge order (MST rows not in any special order)
  star <- cbind(from = 2:50, to = 1, weight = runif(49))
  check(star)
  check(chain[sample(nrow(chain)), ])
})

test_that("hclustMergeOrder handles a very deep tree without stack overflow", {
  n <- 200000
  chain <- cbind(from = 2:n, to = 1:(n - 1), weight = as.numeric(1:(n - 1)))
  res <- hclustMergeOrder(chain, seq_len(n - 1L))
  expect_equal(nrow(res$merge), n - 1L)
  expect_equal(length(unique(res$order)), n)
})

test_that("mst_order", {
  set.seed(1234)
  x <- cbind(rnorm(40), rnorm(40))
  d <- dist(x)

  o <- mst_order(d)
  expect_equal(sort(o$order), 1:40)
  expect_equal(o$order[1], 1L)
  expect_equal(dim(o$mst), c(39L, 3L))
  expect_equal(colnames(o$mst), c("from", "to", "weight"))

  # row k connects the k-th added object to an object that is already in the tree
  expect_equal(o$mst[, "from"], as.numeric(o$order[-1]))
  pos <- match(o$mst[, "to"], o$order)
  expect_true(all(pos < seq_len(39) + 1L))

  # same tree (and total weight) as mst_hclust()
  expect_equal(sort(o$mst[, "weight"]), sort(mst_hclust(d)$height))
  expect_equal(sum(o$mst[, "weight"]), sum(mst_hclust(d)$height))

  # edge weights are the distances between the connected objects
  dm <- as.matrix(d)
  expect_equal(unname(o$mst[, "weight"]),
               dm[cbind(o$mst[, "from"], o$mst[, "to"])])

  # matches the order of OPTICS with unrestricted eps (asymmetric reachability
  # distances are not symmetrized)
  for (k in c(2, 5))
    expect_equal(mst_order(reachdist(x, minPts = k))$order,
                 optics(x, minPts = k)$order)

  # matrix input, labels, smallest case, and invalid input
  expect_equal(mst_order(dm)$order, o$order)
  xl <- x; rownames(xl) <- paste0("p", 1:40)
  expect_equal(mst_order(dist(xl))$labels, rownames(xl))
  expect_equal(mst_order(dist(c(0, 3)))$order, 1:2)
  expect_error(mst_order(dist(1)))
})

test_that("the leaf order of the hierarchy is the order in which Prim's algorithm adds the objects", {
  set.seed(1234)
  x <- matrix(rnorm(120), ncol = 2)
  d <- dist(x)
  expect_equal(mst_hclust(d)$order, mst_order(d)$order)

  # OPTICS (asymmetric reachability distances), also with ties (integer grid)
  expect_equal(mst_hclust(reachdist(x, minPts = 5))$order, optics(x, minPts = 5)$order)
  g <- as.matrix(expand.grid(1:8, 1:8))
  expect_equal(mst_hclust(dist(g))$order, mst_order(dist(g))$order)

  # HDBSCAN* hierarchy
  expect_equal(mst_mrdist(x, minPts = 5)$order, mst_order(mrdist(x, minPts = 5))$order)
  expect_equal(mst_hclust(mrdist(x, minPts = 5))$order, mst_order(mrdist(x, minPts = 5))$order)

  # the left child of every merge is the component that was already in the tree:
  # it contains the object that was added first
  hc <- mst_mrdist(x, minPts = 5)
  rank <- match(seq_len(nrow(x)), hc$order)
  members <- function(v) if (v < 0) -v else c(members(hc$merge[v, 1]), members(hc$merge[v, 2]))
  expect_true(all(vapply(seq_len(nrow(hc$merge)), function(i) {
    min(rank[members(hc$merge[i, 1])]) < min(rank[members(hc$merge[i, 2])])
  }, logical(1))))
})
