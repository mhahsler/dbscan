# Leader Clustering

Fast implementation of the leader clustering algorithm (Hartigan, 1975)
using fixed-radius nearest neighbor search.

## Usage

``` r
leader(x, eps, ...)

# S3 method for class 'leader'
predict(object, newdata, data, ...)
```

## Arguments

- x:

  a data matrix or a data.frame with numeric columns. The rows are
  processed in the given order.

- eps:

  the radius of the neighborhood of a leader (a finite, non-negative
  number).

- ...:

  further arguments for the nearest neighbor search: `search`
  (`"kdtree"`, `"linear"` or `"bdtree"`), `bucketSize`, `splitRule`,
  `shrinkRule` and `approx`. See
  [`frNN()`](https://michael.hahsler.net/dbscan/reference/frNN.md) for
  details. Searching with precomputed distances (`search = "dist"`) is
  not supported.

- object:

  a `leader` clustering object.

- newdata:

  new data points for which the cluster membership should be predicted.
  If `NULL`, the cluster assignment of `data` is returned.

- data:

  the data set used to create the clustering object.

## Value

`leader()` returns an object of class `leader` with the following
components:

- cluster :

  an integer vector with the cluster id of each point in `x`. Cluster
  `k` is the cluster of the `k`-th leader.

- leaders :

  the row numbers of the leaders in `x`, in the order in which they were
  found.

- eps :

  the radius that was used.

- metric :

  the distance metric (`"euclidean"`).

[`predict()`](https://rdrr.io/r/stats/predict.html) returns an integer
vector with the cluster id for each row of `newdata` (0 if no leader is
within `eps`).

## Details

The leader algorithm makes a single pass over the data in the order of
the rows of `x`. A point that is not within `eps` of an existing leader
becomes a new leader and starts a new cluster. Every other point is
assigned to the first leader that is within `eps`. The algorithm is very
fast, but the result depends on the order of the points.

This implementation uses the fixed-radius nearest neighbor search
described in
[`frNN()`](https://michael.hahsler.net/dbscan/reference/frNN.md): Each
new leader claims all of the not yet assigned points in its
`eps`-neighborhood with a single range query. This gives exactly the
same result as the classic algorithm, but only one query per leader (not
per point) is needed and no neighbor lists are stored, so memory use is
linear in the number of points.

Every point is assigned to a cluster, so there are no noise points. A
cluster contains the points within `eps` of its leader, so the points in
a cluster can be up to `2 * eps` apart. Euclidean distances are used.

### Predicting cluster membership

[`predict()`](https://rdrr.io/r/stats/predict.html) assigns new points
to the cluster of the nearest leader within a distance of `eps`. New
points that are farther than `eps` from all leaders are not covered by
the clustering and are assigned to cluster 0. Note that the original
algorithm assigns a point to the *first* leader within `eps`, while
[`predict()`](https://rdrr.io/r/stats/predict.html) uses the *nearest*
leader. These can differ for points that are close to several leaders.

## References

Hartigan, John A. (1975). *Clustering Algorithms.* John Wiley & Sons,
New York.

## See also

[`frNN()`](https://michael.hahsler.net/dbscan/reference/frNN.md),
[`dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.md)

Other clustering functions:
[`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md),
[`dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.md),
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md),
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md),
[`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md),
[`ncluster()`](https://michael.hahsler.net/dbscan/reference/ncluster.md),
[`optics()`](https://michael.hahsler.net/dbscan/reference/optics.md),
[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)

## Author

Michael Hahsler

## Examples

``` r
data(moons)

res <- leader(moons, eps = .2)
res
#> Leader clustering for 100 objects.
#> Parameters: eps = 0.2
#> Using euclidean distances.
#> The clustering contains 42 cluster(s).
#> 
#>  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 
#>  2  3  4  3  3  2  3  3  1  2  2  3  2  2  2  3  3  1  2  1  1  1  1  1  4  3 
#> 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 
#>  2  7  7  2  2  2  4  4  4  2  1  1  1  1  1  1 
#> 
#> Available fields: cluster, leaders, eps, metric

plot(moons, col = res$cluster, pch = 16, cex = .5)
points(moons[res$leaders, ], pch = 3, cex = 2, lwd = 2)


## the result depends on the order of the points
set.seed(1)
res2 <- leader(moons[sample(nrow(moons)), ], eps = .2)
c(ncluster(res), ncluster(res2))
#> [1] 42 46

## assign new points to the nearest leader (0 means no leader within eps)
newdata <- rbind(c(0, 0), c(1, 0.5), c(5, 5))
predict(res, newdata, data = moons)
#> [1] 12 17  0
```
