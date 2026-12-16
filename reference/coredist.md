# Core, Reachability, and Mutual Reachability Distances

Calculate the core distance of each point and the pairwise reachability
and mutual reachability distances derived from it. These distances are
the basis of
[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md) and
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).

## Usage

``` r
coredist(x, minPts = 5, ...)

mrdist(x, minPts = 5, coredist = NULL)

reachdist(x, minPts = 5, coredist = NULL)
```

## Arguments

- x:

  a data matrix (Euclidean distances are used) or a
  [dist](https://rdrr.io/r/stats/dist.html) object calculated with an
  arbitrary distance metric.

- minPts:

  integer; the core distance of a point is the distance to its
  (`minPts - 1`)-th nearest neighbor (`minPts` includes the point
  itself), as in
  [`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md)
  and
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).
  The default of 5 is a common starting point. It is not used by
  `reachdist()`, `mrdist()`, and
  [`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  if `coredist` is specified.

- ...:

  additional arguments are passed on to
  [`kNNdist()`](https://michael.hahsler.net/dbscan/reference/kNNdist.md).

- coredist:

  numeric vector with precomputed core distances (optional), one for
  each point in `x`.

## Value

`coredist()` returns a vector with the core distance for each data
point.

`reachdist()` returns a square, asymmetric numeric matrix with the
reachability distance `rd(p, o)` from the point in row `p` to the point
in column `o`. The diagonal is 0.

`mrdist()` returns a [dist](https://rdrr.io/r/stats/dist.html) object
containing pairwise mutual reachability distances.

## Details

The three distances are related as follows:

- `coredist()`: The core distance is defined for each point as the
  distance to its (`minPts - 1`)-th nearest neighbor (`minPts` includes
  the point itself). It is a density estimate where larger values for
  `minPts` lead to larger and smoother estimates. The core distance is
  calculated using
  [`kNNdist()`](https://michael.hahsler.net/dbscan/reference/kNNdist.md)
  with `k = minPts - 1`. For matrix data, a fast k-d tree based on
  Euclidean distance is used. Additional parameters to `coredist()` are
  passed on to
  [`kNNdist()`](https://michael.hahsler.net/dbscan/reference/kNNdist.md).

- `reachdist()`: The reachability distance used by
  [OPTICS](https://michael.hahsler.net/dbscan/reference/optics.md) to
  reach the point `o` from the point `p` is
  `rd(p, o) = max(coredist(p), d(p, o))`. Since `rd(p, o)` is in general
  not equal to `rd(o, p)`, the result is an asymmetric **matrix** and
  not a [dist](https://rdrr.io/r/stats/dist.html) object.
  [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  and
  [`mst_order()`](https://michael.hahsler.net/dbscan/reference/mst_order.md)
  accept this matrix directly and do not symmetrize it, so
  `mst_order(reachdist(x, minPts))` gives the OPTICS order.

- `mrdist()`: The mutual reachability distance used by
  [HDBSCAN](https://michael.hahsler.net/dbscan/reference/hdbscan.md) is
  defined between two points as
  `mrd(a, b) = max(coredist(a), coredist(b), dist(a, b))`. It is
  symmetric (a [dist](https://rdrr.io/r/stats/dist.html) object is
  returned) and has the effect of increasing distances in low density
  areas, separating clusters better.

To use non-Euclidean distances, call these functions with a precomputed
distance matrix.

**Note:** OPTICS and HDBSCAN do not need these distance matrices. They
calculate the distances on the fly (see also
[`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
for HDBSCAN), which needs much less memory. `reachdist()` and `mrdist()`
need \\O(n^2)\\ memory and are provided for inspection, teaching, and
use with other algorithms on small to medium-sized data sets.

## References

Ankerst, M., M. M. Breunig, H.-P. Kriegel, J. Sander (1999). OPTICS:
Ordering Points To Identify the Clustering Structure. *ACM SIGMOD
international conference on Management of data.* ACM Press. pp. 49–60.

Campello, R. J. G. B., D. Moulavi, J. Sander (2013). Density-Based
Clustering Based on Hierarchical Density Estimates. *Pacific-Asia
Conference on Knowledge Discovery and Data Mining*, Springer, pp.
160–172.
[doi:10.1007/978-3-642-37456-2_14](https://doi.org/10.1007/978-3-642-37456-2_14)

## See also

[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[reachability](https://michael.hahsler.net/dbscan/reference/reachability.md),
[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md),
and
[`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md).

Other HDBSCAN functions:
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md),
[`glosh()`](https://michael.hahsler.net/dbscan/reference/glosh.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md),
[`mst_order()`](https://michael.hahsler.net/dbscan/reference/mst_order.md)

Other clustering functions:
[`dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.md),
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md),
[`leader()`](https://michael.hahsler.net/dbscan/reference/leader.md),
[`ncluster()`](https://michael.hahsler.net/dbscan/reference/ncluster.md),
[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md),
[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)

## Examples

``` r
data(moons)
x <- moons[1:6, ]

## core distance: distance to the (minPts - 1)-th nearest neighbor
cd <- coredist(x, minPts = 3)
cd
#>         1         2         3         4         5         6 
#> 0.8715570 0.9593445 0.4393259 0.6207701 0.6207701 0.9593445 

## reachability distances are not symmetric (OPTICS)
rd <- reachdist(x, minPts = 3)
rd
#>           1         2         3         4         5         6
#> 1 0.0000000 0.8715570 2.1709095 2.4428972 2.0654678 0.8715570
#> 2 0.9593445 0.0000000 1.3290857 1.6530197 1.2072905 0.9593445
#> 3 2.1709095 1.3290857 0.0000000 0.4393259 0.4393259 2.2432764
#> 4 2.4428972 1.6530197 0.6207701 0.0000000 0.6207701 2.5998970
#> 5 2.0654678 1.2072905 0.6207701 0.6207701 0.0000000 2.0975523
#> 6 0.9593445 0.9593445 2.2432764 2.5998970 2.0975523 0.0000000
isSymmetric(rd)
#> [1] FALSE

## mutual reachability distances are symmetric (HDBSCAN)
mrd <- mrdist(x, minPts = 3)
mrd
#>           1         2         3         4         5
#> 2 0.9593445                                        
#> 3 2.1709095 1.3290857                              
#> 4 2.4428972 1.6530197 0.6207701                    
#> 5 2.0654678 1.2072905 0.6207701 0.6207701          
#> 6 0.9593445 0.9593445 2.2432764 2.5998970 2.0975523

## precomputed core distances can be reused
all.equal(mrdist(x, coredist = cd), mrd)
#> [1] TRUE
```
