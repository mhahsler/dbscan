test_that("coredist, reachdist, and mrdist are consistent", {
  set.seed(1234)
  x <- matrix(rnorm(40), ncol = 2)
  cd <- coredist(x, minPts = 4)
  expect_length(cd, nrow(x))
  expect_equal(cd, coredist(dist(x), minPts = 4))

  # reachability distance: asymmetric, rd(p, o) = max(coredist(p), d(p, o))
  rd <- reachdist(x, minPts = 4)
  d <- as.matrix(dist(x))
  expect_equal(dim(rd), c(nrow(x), nrow(x)))
  expect_equal(rd[2, 5], max(cd[2], d[2, 5]))
  expect_equal(unname(diag(rd)), rep(0, nrow(x)))
  expect_false(isSymmetric(rd))
  expect_equal(reachdist(x, coredist = cd), rd)

  # mutual reachability distance: symmetric max of both core distances
  mrd <- mrdist(x, minPts = 4)
  expect_s3_class(mrd, "dist")
  expect_equal(as.matrix(mrd)[2, 5], max(cd[2], cd[5], d[2, 5]))
  expect_equal(mrdist(x, coredist = cd), mrd)

  # minPts defaults to 5
  expect_equal(reachdist(x), reachdist(x, minPts = 5))
  expect_equal(mrdist(x), mrdist(x, minPts = 5))
  expect_equal(coredist(x), coredist(x, minPts = 5))
  expect_error(reachdist(x, coredist = cd[1:3]), "coredist")
})
