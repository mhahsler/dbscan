# Nearest-Neighbor Clustering

The **dbscan** package ([Hahsler et al. 2019](#ref-hahsler2019dbscan))
implements two clustering algorithms based on shared nearest neighbors:

- [`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md)
  implements Jarvis–Patrick clustering ([Jarvis and Patrick
  1973](#ref-jarvis1973)); and
- [`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)
  implements shared nearest neighbor (SNN) clustering ([Ertöz et al.
  2003](#ref-ertoz2003finding)) with a DBSCAN-style density step.

Both algorithms replace the original distances between observations with
a local similarity: two observations are more similar when their lists
of nearest neighbors have a large overlap. This can be useful when
Euclidean distance alone does not describe local cluster structure well,
especially in data with irregular shapes or differing local densities.

## Shared nearest neighbors

For each observation, first find its `k` nearest neighbors. The
shared-neighbor similarity between two observations is the number of
neighbors appearing in both lists. The package treats each observation
as part of its own neighborhood when counting shared neighbors, and the
resulting similarity is between `0` and `k`.

The algorithms use this information differently:

| Function | Link or neighborhood rule | Cluster formation | Noise model |
|:---|:---|:---|:---|
| [`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md) | Mutual nearest neighbors sharing at least `kt` neighbors | Connected components | No; isolated observations form small clusters |
| [`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md) | Mutual nearest neighbors sharing at least `eps` neighbors | DBSCAN-style core, border, and density-connected points | Yes; label `0` denotes noise |

The thresholds `kt` and `eps` are counts of shared neighbors. In
particular, `eps` in
[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)
is not a distance radius and has a different meaning from `eps` in
[`dbscan()`](https://michael.hahsler.net/dbscan/reference/dbscan.md).

## Example data

We use the `DS3` data supplied with the package. It contains six
irregularly-shaped groups together with noise and a sinusoidal structure
that intersects the groups.

``` r

data("Dataset_1")
x <- Dataset_1[, c("x", "y")]

clplot(x, cl = Dataset_1$class)
```

![](nnclustering_files/figure-html/data-1.png)

For numeric matrices and data frames, both functions use Euclidean
distance and fast k-d tree nearest-neighbor search. Variable scales
therefore matter. Standardize variables when their units are not
comparable and scaling is appropriate for the application.

## Jarvis–Patrick clustering

Jarvis–Patrick clustering links two observations when both of the
following conditions hold:

1.  Each observation is in the other’s `k`-nearest-neighbor list.
2.  Their neighborhoods share at least `kt` neighbors.

Connected observations form clusters. Here we use neighborhoods of 20
points and require 15 shared neighbors.

``` r

jp <- jpclust(x, k = 20, kt = 15)
c(clusters = ncluster(jp), noise = nnoise(jp))
#> clusters    noise 
#>       46        0
```

Cluster assignments are stored in `jp$cluster` in the same order as the
rows of `x`. The result also records the algorithm name, distance
metric, and parameters.

``` r

names(jp)
#> [1] "cluster" "type"    "metric"  "param"
jp$param
#> $k
#> [1] 20
#> 
#> $kt
#> [1] 15
head(jp$cluster)
#> [1] 1 1 1 1 1 1
```

The convenience function
[`clplot()`](https://michael.hahsler.net/dbscan/reference/hullplot.md)
marks observations by cluster. It uses the first two columns when the
data have more than two dimensions.

``` r

clplot(x, jp, cex = 0.25, main = "Jarvis-Patrick clustering")
#> Warning in hullplot(x, cl = cl, col = col, pch = pch, cex = cex, main = main, :
#> Not enough colors. Some colors will be reused.
```

![](nnclustering_files/figure-html/jp-plot-1.png)

Jarvis–Patrick clustering has no explicit concept of noise. Observations
not connected to a larger group become singleton or other small clusters
rather than receiving label `0`. Conversely, a chain of qualifying links
can join larger structures. In this example, the sinusoidal points can
connect groups that otherwise appear separate.

Increasing `kt` makes the link rule stricter. This removes edges from
the shared-neighbor graph and can split clusters or create more small
components. Decreasing `kt` adds edges and can merge clusters through
chaining.

``` r

jp_settings <- c(10, 15, 18)
jp_fits <- lapply(
  jp_settings,
  function(threshold) jpclust(x, k = 20, kt = threshold)
)

data.frame(
  kt = jp_settings,
  clusters = vapply(jp_fits, ncluster, integer(1)),
  singleton_clusters = vapply(
    jp_fits,
    function(fit) sum(table(fit$cluster) == 1L),
    integer(1)
  )
)
#>   kt clusters singleton_clusters
#> 1 10       25                 17
#> 2 15       46                 32
#> 3 18      111                 52
```

The required range is `1 <= kt <= k`. A useful setting should preserve
stable, meaningful components without fragmenting the data into many
tiny clusters.

## Shared nearest neighbor clustering

[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)
adds a density model to the shared-neighbor graph:

1.  Build `k`-nearest-neighbor lists and their shared-neighbor
    similarities.
2.  Retain mutual-neighbor relationships when they share at least `eps`
    neighbors.
3.  Treat an observation as a core point if its SNN neighborhood
    contains at least `minPts` points.
4.  Join density-connected core points and optionally assign border
    points.

For the example, two neighbors must share at least 10 of their 20
neighbors, and an observation needs a sufficiently dense SNN
neighborhood of at least 15 points to become a core point.

``` r

snn <- sNNclust(x, k = 20, eps = 10, minPts = 15)
snn
#> SharedNN clustering for 925 objects.
#> Parameters: k = 20, eps = 10, minPts = 15, borderPoints = 1
#> The clustering contains 5 cluster(s) and 69 noise points.
#> 
#>   0   1   2   3   4   5 
#>  69 203 206 210 213  24 
#> 
#> Available fields: cluster, type, param, metric
```

As with DBSCAN, positive integers are arbitrary cluster identifiers and
`0` denotes noise.

``` r

clplot(x, snn, cex = 0.25, main = "Shared nearest neighbor clustering")
```

![](nnclustering_files/figure-html/snn-plot-1.png)

The parameters control different parts of the algorithm:

- `k` determines the scale at which local neighborhoods are compared.
  Small values emphasize very local structure; large values smooth the
  similarities over a wider neighborhood.
- `eps` is the minimum number of shared neighbors needed for an SNN
  relationship. Increasing it makes similarity more selective.
- `minPts` is the density requirement in the thresholded SNN graph.
  Increasing it makes core-point status more difficult to attain and
  generally produces more noise.
- `borderPoints = TRUE`, the default, assigns non-core observations
  adjacent to a core cluster. Set it to `FALSE` for a core-points-only
  result analogous to DBSCAN\*.

Cluster counts alone do not identify the best solution. Examine whether
the important groups persist, whether points labeled as noise are
plausible, and whether conclusions are stable under small parameter
changes.

## Reuse a nearest-neighbor search

Nearest-neighbor search can be computed once and reused. This is
especially helpful when comparing algorithms or parameter settings on a
large data set. Compute at least the largest `k` that any later fit will
need.

``` r

nn <- kNN(x, k = 30)

jpclust(nn, k = 20, kt = 15)
#> Jarvis-Patrick clustering for 925 objects.
#> Parameters: k = 20, kt = 15
#> The clustering contains 46 cluster(s) and 0 noise points.
#> 
#>   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15  16  17  18  19  20 
#> 205 209 213 213  21   1   1   1   1  11   1   1   1   3   2   4   1   1   1   1 
#>  21  22  23  24  25  26  27  28  29  30  31  32  33  34  35  36  37  38  39  40 
#>   1   1   2   2   4   1   1   1   1   1   1   1   1   2   1   2   1   1   1   1 
#>  41  42  43  44  45  46 
#>   1   1   1   1   1   1 
#> 
#> Available fields: cluster, type, metric, param
```

When the full stored neighborhood should be used, `k` may be omitted
from
[`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md)
because it can be recovered from the `kNN` object. Keep `k` explicit
when using only the first part of a larger precomputed neighborhood.

## Inspect the shared-neighbor graph

The lower-level
[`sNN()`](https://michael.hahsler.net/dbscan/reference/sNN.md) function
exposes the shared-neighbor calculation. Its `shared` matrix gives the
similarity between each observation and each of its `k` nearest
neighbors.

``` r

shared_nn <- sNN(nn, k = 20, jp = TRUE, sort = FALSE)
shared_nn
#> shared-nearest neighbors for 925 objects (k=20, kt=NULL).
#> Available fields: dist, id, k, sort, metric, shared, sort_shared
table(shared_nn$shared)
#> 
#>    0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15 
#> 2654    2   10   16   10   12    8   32   60  218  598 1150 1460 1706 1702 1440 
#>   16   17   18   19   20 
#> 1642 1766 1736 1612  666
```

Using `jp = TRUE` reproduces the mutual-neighbor similarity used
internally by
[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md).
Use this distribution as a diagnostic when selecting a shared-neighbor
threshold.
[`sNN()`](https://michael.hahsler.net/dbscan/reference/sNN.md) can also
apply a threshold directly and its graph can be inspected with
[`adjacencylist()`](https://michael.hahsler.net/dbscan/reference/NN.md)
or plotted for small data sets; see
[`?sNN`](https://michael.hahsler.net/dbscan/reference/sNN.md).

## Use a precomputed distance matrix

Both clustering functions also accept a `dist` object. This permits
other distance measures, at the cost of storing all pairwise distances
and giving up the fast k-d tree search.

``` r

d <- dist(x, method = "manhattan")

jpclust(d, k = 20, kt = 15)
```

The distance matrix must be finite. Choose a distance measure,
transformations, and scaling based on the meaning of the variables
rather than solely on the resulting number of clusters.

## Which method should you use?

Use
[`jpclust()`](https://michael.hahsler.net/dbscan/reference/jpclust.md)
when a simple connected-components interpretation of mutual
shared-neighbor links is appropriate and small components are
meaningful. Use
[`sNNclust()`](https://michael.hahsler.net/dbscan/reference/sNNclust.md)
when the analysis needs an explicit density requirement, noise labels,
or control over core and border points. For either method, `k` sets the
neighborhood scale and should reflect the smallest local structure that
needs to be retained.

## References

Ertöz, Levent, Michael Steinbach, and Vipin Kumar. 2003. “Finding
Clusters of Different Sizes, Shapes, and Densities in Noisy, High
Dimensional Data.” *Proceedings of the 2003 SIAM International
Conference on Data Mining (SDM)*, 47–58.
<https://doi.org/10.1137/1.9781611972733.5>.

Hahsler, Michael, Matthew Piekenbrock, and Derek Doran. 2019. “dbscan:
Fast Density-Based Clustering with R.” *Journal of Statistical Software*
91 (1): 1–30. <https://doi.org/10.18637/jss.v091.i01>.

Jarvis, R. A., and E. A. Patrick. 1973. “Clustering Using a Similarity
Measure Based on Shared Near Neighbors.” *IEEE Transactions on
Computers* C-22 (11): 1025–34.
<https://doi.org/10.1109/T-C.1973.223640>.
