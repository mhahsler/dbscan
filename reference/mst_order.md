# Order in Which Prim's Algorithm Adds Objects to the MST

Returns the order in which Prim's algorithm adds the objects to the
minimum spanning tree (MST) together with the tree itself, so the MST
can be visualized.

## Usage

``` r
mst_order(x)
```

## Arguments

- x:

  a [dist](https://rdrr.io/r/stats/dist.html) object or a square numeric
  matrix (possibly asymmetric, with a diagonal of 0) with finite
  distances for at least two objects. A matrix is not symmetrized. See
  [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md).

## Value

a list with the components

- order:

  integer vector with the objects in the order in which they were added
  to the MST. The first object is always 1.

- mst:

  numeric matrix with the columns `from`, `to` and `weight` and one row
  for each of the \\n-1\\ edges of the MST. Row `k` is the edge that
  connected object `order[k + 1]` (`from`) to the tree (`to` is its
  parent, i.e., an object that was already in the tree).

- labels:

  the labels of the objects (if `x` has any).

## Details

Prim's algorithm starts with the first object and repeatedly adds the
unvisited object that is closest to the tree built so far. This is the
same traversal that
[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
uses to build the MST and, for the asymmetric matrix returned by
[`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md),
the order used by OPTICS when `eps` is not restricted (see
[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md)).
The leaf order (`$order`) of the hierarchies returned by
[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
and
[`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
is the same order with the first object on the left of the tree.

## See also

[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md),
[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md)

Other HDBSCAN functions:
[`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md),
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md),
[`glosh()`](https://michael.hahsler.net/dbscan/reference/glosh.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)

## Examples

``` r
data("moons")
x <- moons[1:100, ]
o <- mst_order(reachdist(x, minPts = 5))
head(o$order)
#> [1]  1 22 24 29  6 31
head(o$mst)
#>      from to    weight
#> [1,]   22  1 0.3124803
#> [2,]   24  1 0.3124803
#> [3,]   29 24 0.2919872
#> [4,]    6 29 0.2372841
#> [5,]   31 29 0.2372841
#> [6,]   35 31 0.2160364

## visualize the MST and the order in which the objects were added
plot(x, col = "gray", pch = 19)
segments(x[o$mst[, "from"], 1], x[o$mst[, "from"], 2],
         x[o$mst[, "to"], 1], x[o$mst[, "to"], 2])
text(x[o$order[1:10], ], labels = 1:10, pos = 3, col = "red")


## Relationship to OPTICS: OPTICS with an unrestricted eps visits the objects
## in the order in which Prim's algorithm adds them to the MST of the
## asymmetric reachability distances max(coredist(p), d(p, o)) (see
## reachdist()). The reachability distance of an object is the weight of
## the MST edge that connected it.
o <- mst_order(reachdist(x, minPts = 5))
optics_res <- optics(x, minPts = 5)
all.equal(o$order, optics_res$order)
#> [1] TRUE

## The reachability plot shows the MST edge weights in this order.
plot(optics_res)
```
