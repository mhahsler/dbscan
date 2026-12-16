## brute-force reference: assign each point to the first leader within eps
.leader_ref <- function(x, eps) {
  n <- nrow(x)
  cluster <- integer(n)
  leaders <- integer(0)
  for (i in seq_len(n)) {
    d <- if (length(leaders))
      sqrt(colSums((t(x[leaders, , drop = FALSE]) - x[i, ])^2))
    else numeric(0)
    hit <- which(d <= eps)
    if (length(hit)) cluster[i] <- hit[1L]
    else {
      leaders <- c(leaders, i)
      cluster[i] <- length(leaders)
    }
  }
  list(cluster = cluster, leaders = leaders)
}

test_that("leader matches the brute-force algorithm", {
  set.seed(1234)
  x <- cbind(runif(300), runif(300), runif(300))

  for (eps in c(0, .1, .3, 2)) {
    ref <- .leader_ref(x, eps)
    for (search in c("kdtree", "linear", "bdtree")) {
      res <- leader(x, eps, search = search)
      expect_s3_class(res, "leader")
      expect_identical(res$cluster, ref$cluster)
      expect_identical(res$leaders, ref$leaders)
    }
  }

  res <- leader(x, .3)
  expect_equal(ncluster(res), length(res$leaders))
  expect_equal(nnoise(res), 0L)
  expect_equal(nobs(res), 300L)
  expect_output(print(res), "Leader clustering for 300 objects")

  ## data.frame input and a single point
  expect_identical(leader(as.data.frame(x), .3)$cluster, res$cluster)
  expect_identical(leader(x[1, , drop = FALSE], .3)$cluster, 1L)
})

test_that("leader validates its arguments", {
  x <- matrix(runif(20), ncol = 2)
  expect_error(leader(x, eps = -1))
  expect_error(leader(x, eps = NA))
  expect_error(leader(x))
  expect_error(leader(x, .1, foo = 1), "Unknown parameter")
  expect_error(leader(x, .1, search = "dist"), "does not support")
  x[1, 1] <- NA
  expect_error(leader(x, .1))
})

test_that("predict for leader works", {
  set.seed(2)
  x <- cbind(runif(200), runif(200))
  res <- leader(x, .1)

  expect_identical(predict(res, NULL, data = x), res$cluster)

  ## leaders are assigned to their own cluster (distance 0)
  expect_identical(predict(res, x[res$leaders, ], data = x),
    seq_along(res$leaders))

  ## nearest leader within eps, 0 if none
  q <- rbind(x[5, ] + .001, c(10, 10))
  pr <- predict(res, q, data = x)
  d <- sqrt(colSums((t(x[res$leaders, ]) - q[1, ])^2))
  expect_equal(pr[1], if (min(d) <= .1) which.min(d) else 0L)
  expect_equal(pr[2], 0L)

  expect_error(predict(res, matrix(1, 1, 3), data = x))
})
