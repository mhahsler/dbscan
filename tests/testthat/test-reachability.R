test_that("as.reachability() does not depend on the dendrogram labels", {
  x <- as.matrix(iris[1:20, 1:4])
  for (labels in list(NULL, paste0("p", 1:20))) {
    rownames(x) <- labels
    hc <- hclust(dist(x), method = "single")
    reach <- as.reachability(as.dendrogram(hc))
    expect_identical(reach$order, hc$order)
    expect_equal(sort(reach$reachdist), c(hc$height, Inf))
  }
})
