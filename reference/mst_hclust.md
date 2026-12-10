# Minimum Spanning Tree Hierarchies

Computes the minimum spanning tree (MST) of a graph with Prim's
algorithm and returns it as a single-linkage hierarchy
([hclust](https://rdrr.io/r/stats/hclust.html) object).

## Usage

``` r
mst_hclust(x)

mst_dist(x)

mst_mrdist(x, minPts, coredist = NULL)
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
  It can be omitted if `coredist` is specified. If given, it is stored
  in the result.

- coredist:

  optional vector with the core distance of each point. If `NULL`, then
  it is calculated with
  [`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)
  (and `minPts` is required).

## Value

an [hclust](https://rdrr.io/r/stats/hclust.html) object representing the
single-linkage hierarchy of the MST. Note: the rows of the `merge`
matrix keep the order in which the MST was built and are **not**
normalized to the convention documented in
[hclust](https://rdrr.io/r/stats/hclust.html) (singletons before
clusters, singletons in increasing index order, clusters in increasing
step order). The raw order is kept so that cluster ids stay consistent
with
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).
Code that relies on this convention (e.g., other packages reading
`$merge` directly) may fail or give unexpected results. The `method`
component is `"robust single"`. `dist.method` is taken from the
`"method"` attribute of `x` for `mst_hclust()` (it is omitted if `x` has
none; it is `"symmetrized (max)"` for an asymmetric matrix) and is
`"mutual reachability (euclidean)"` for `mst_mrdist()`. `mst_mrdist()`
also stores `minPts` in the result (if specified).

## Details

- `mst_hclust()` computes the MST of the complete graph defined by a
  [dist](https://rdrr.io/r/stats/dist.html) object or by a square
  distance matrix. A matrix may be **asymmetric**, like the result of
  [`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md).
  Then it is made symmetric first by using the larger of the two
  distances `max(x[i, j], x[j, i])` (for
  [`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)
  this is the mutual reachability distance, see
  [`mrdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)).
  The matrix needs finite values and a diagonal of 0.

- `mst_dist()` is the previous name of `mst_hclust()` and is deprecated.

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
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)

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

## same as
all.equal(hc_mr$merge, hc_mr2$merge)
#> [1] TRUE

## An asymmetric reachability distance matrix is symmetrized with the
## maximum. This results in the mutual reachability distance.
rd <- reachdist(moons, minPts = 5)
hc_rd <- mst_hclust(rd)
all.equal(hc_rd$merge, hc_mr$merge)
#> [1] TRUE

## mst_dist() is the deprecated name of mst_hclust()
suppressWarnings(mst_dist(d))
#> 
#> Call:
#> mst_dist(x = d)
#> 
#> Cluster method   : robust single 
#> Distance         : mutual reachability (euclidean) 
#> Number of objects: 100 
#> 
```
