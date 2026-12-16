# Minimum Spanning Tree Hierarchies

Computes the minimum spanning tree (MST) of a graph with Prim's
algorithm and returns it as a single-linkage hierarchy
([hclust](https://rdrr.io/r/stats/hclust.html) object).

## Usage

``` r
mst_hclust(x)

mst_mrdist(x, minPts = 5, coredist = NULL)

mst_dist(x)
```

## Arguments

- x:

  for `mst_hclust()` a [dist](https://rdrr.io/r/stats/dist.html) object
  or a square numeric matrix (possibly asymmetric, with a diagonal of 0)
  with finite distances for at least two objects. For `mst_mrdist()` a
  data matrix (or an object that can be converted to a numeric matrix)
  with finite values.

- minPts:

  integer; minimum number of points used to calculate the core distances
  (see
  [`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)).
  The default of 5 is a common starting point. It is not used if
  `coredist` is specified, but it is stored in the result if it is
  given.

- coredist:

  optional vector with the core distance of each point. If `NULL`, then
  it is calculated with
  [`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)
  using `minPts`.

## Value

an [hclust](https://rdrr.io/r/stats/hclust.html) object representing the
single-linkage hierarchy of the MST. Note: the rows of the `merge`
matrix keep the order in which the MST was built and are **not**
normalized to the convention documented in
[hclust](https://rdrr.io/r/stats/hclust.html) (singletons before
clusters, singletons in increasing index order, clusters in increasing
step order). The raw order is kept so that cluster ids stay consistent
with
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
but code that relies on this convention (e.g., other packages reading
`$merge` directly) may fail or give unexpected results.

## Details

- `mst_hclust()` is a general function that converts a distance object
  into its MST and the corresponding single-linkage hierarchy.
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
  uses it when it is given a distance object (or matrix), applied to the
  mutual reachability distances (see
  [`mrdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)).
  [`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md)
  extracts the stable clusters from the resulting hierarchy. It computes
  the MST of the complete graph defined by a
  [dist](https://rdrr.io/r/stats/dist.html) object or by a square
  distance matrix. A matrix may be **asymmetric**, like the result of
  [`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md).
  The matrix needs finite values and a diagonal of 0.

- `mst_mrdist()` computes the MST of the graph of mutual reachability
  distances (see
  [`mrdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md))
  directly from a data matrix and `minPts`. The core distances are
  calculated first (see
  [`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)).
  The mutual reachability distances are computed on the fly, so **no
  complete distance matrix is created**. This saves memory (\\O(n d)\\
  instead of \\O(n^2)\\) and is used by
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
  for data matrices. The result is the same as
  `mst_hclust(mrdist(x, minPts))`. Only Euclidean distances are
  supported.

- `mst_dist()` is the previous name of `mst_hclust()` and is deprecated.

MSTs are not unique if there are ties in the distances. Many ties are
very likely for mutual reachability distances constructed as
`mrd(a, b) = max(coredist(a), coredist(b), dist(a, b))`. Ties in this
implementation are broken in order of the rows in the input data which
is consistent with many other implementations.

[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md)
can be used to extract stable clusters from an MST.

## See also

Other HDBSCAN functions:
[`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md),
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md),
[`glosh()`](https://michael.hahsler.net/dbscan/reference/glosh.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[`mst_order()`](https://michael.hahsler.net/dbscan/reference/mst_order.md)

## Examples

``` r
data("moons")

## MST of a mutual reachability distance matrix
d <- mrdist(moons, minPts = 5)
hc_mr <- mst_hclust(d)
hc_mr
#> 
#> Call:
#> mst_hclust(x = d)
#> 
#> Cluster method   : robust single 
#> Distance         : mutual reachability (euclidean) 
#> Number of objects: 100 
#> 
plot(hc_mr)


## MST of the mutual reachability graph without creating the distance matrix.
hc_mr2 <- mst_mrdist(moons, minPts = 5)
plot(hc_mr2)


## Use an asymmetric reachability distance matrix (OPTICS)
rd <- reachdist(moons, minPts = 5)
hc_rd <- mst_hclust(rd)
plot(hc_rd)


# same order as OPTICS
all.equal(hc_rd$order, optics(moons, minPts = 5)$order)
#> [1] TRUE
```
