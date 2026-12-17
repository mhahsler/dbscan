# HDBSCAN: Using Hierarchical DBSCAN

The **dbscan** package ([Hahsler et al. 2019](#ref-hahsler2019dbscan))
provides a fast implementation of Hierarchical DBSCAN (HDBSCAN) and
related algorithms for R. Nearest-neighbor searches use k-d trees, and
for data matrices the minimum spanning tree (MST) is computed with
Prim’s algorithm without materializing the full distance matrix. This
vignette introduces the corresponding interface.

We use a simple sample dataset:

``` r

library("dbscan")
data("moons")
plot(moons, pch=20, asp = 1)
```

![](hdbscan_files/figure-html/unnamed-chunk-1-1.png)

To run HDBSCAN, pass the data and the single parameter `minPts` to
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).

``` r

  cl <- hdbscan(moons, minPts = 5)
  cl
#> HDBSCAN clustering for 100 objects.
#> Parameters: minPts = 5
#> The clustering contains 3 cluster(s) and 0 noise points.
#> 
#>  1  2  3 
#> 50 25 25 
#> 
#> Available fields: cluster, minPts, coredist, cluster_scores,
#>                   membership_prob, outlier_scores, hc
```

The flat clustering is stored in the `cluster` component. Noise points
are assigned the cluster id 0, so we add 1 to obtain valid color
indices.

``` r

 plot(moons, col=cl$cluster+1, pch=20, asp = 1)
```

![](hdbscan_files/figure-html/clust-1.png)

The clustering recovers the intuitive, arbitrarily shaped groups in the
data.

## The HDBSCAN algorithm

HDBSCAN ([R. J. Campello et al. 2013](#ref-campello2013density))
computes the hierarchical cluster tree representing density estimates
along with the stability-based flat cluster extraction. HDBSCAN
essentially computes the hierarchy of all DBSCAN\* clusterings, and then
uses a stability-based extraction method to find optimal cuts in the
hierarchy, thus producing a flat solution. It uses Prim’s algorithm and
is memory efficient by avoiding to create a complete distance matrix.

The algorithm uses as the main parameter `minPts` which is used in
several of the HDBSCAN steps:

1.  Compute mutual reachability distances from core distances. For core
    distances, `minPts` is a smoothing parameter for the density
    estimates; larger values for `minPts` give larger and smoother
    density estimates.
2.  Construct a minimum spanning tree from the mutual reachability
    distances.
3.  Prune the tree using stability. Here `minPts` controls the minimum
    cluster size because splits are only allowed when both branches have
    at least `minPts` points.
4.  Extract the clusters from the pruned tree.

The individual steps are described in the following.

### Core and mutual reachability distances

HDBSCAN\* replaces the distance between two points with their mutual
reachability distance, which increases distances in low density areas
and separates clusters better. The core distance and mutual reachability
distance can be calculated with
[`coredist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)
and
[`mrdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md).
To use non-Euclidean distances, call
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
with a precomputed distance matrix.

### Minimum spanning tree construction

[`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
constructs a MST from the mutual reachability distance matrix. Since
distance matrices are of size \\O(n^2)\\ and thus can become very large,
[`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
is also provided, which directly constructs the MST from matrix data
without creating the full distance matrix. This reduces memory
complexity to \\O(d n)\\ and speeds up the calculation, but only works
with Euclidean distances.

### Tree pruning and cluster selection

The MST is pruned using stability and clusters are extracted in the
unsupervised version implemented in
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md).
Stability is the excess-of-mass measure defined for HDBSCAN\*. In the
cluster tree, a child cluster replaces its parent only if the children’s
combined stability is larger than the parent’s, so long-lived, high-mass
clusters are favored.

The original HDBSCAN algorithm uses one `minPts` value that sets both
the density smoothing and the minimum cluster size. The user can specify
a different cluster size via `min_cluster_size` or call
[`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md)
with the new `minPts`, e.g., `extractFOSC(cl, minPts = 20)`. This keeps
the density estimates using the original `minPts` and the hierarchy of
`cl`, but recomputes stability and cluster extraction using the new
`minPts` value for the minimum cluster size.

## Creating a HDBSCAN\* hierarchy

The `hdbscan` object contains a hierarchical representation of all
DBSCAN\* clusterings for the given `minPts`. The hierarchy is stored in
the `hc` component as an `hclust` object (see
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)).

``` r

cl$hc
#> 
#> Call:
#> mst_mrdist(x = x, minPts = minPts, coredist = coredist)
#> 
#> Cluster method   : robust single 
#> Distance         : mutual reachability (euclidean) 
#> Number of objects: 100
```

The object can be used with functions that accept `hclust` objects.
Note, however, that the hierarchy is a single-linkage hierarchy under
the mutual reachability distance (see ([R. J. Campello et al.
2013](#ref-campello2013density))), which
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) does not
provide as a linkage method. It is called the “HDBSCAN\* hierarchy” in
([R. J. Campello et al. 2013](#ref-campello2013density); [Campello et
al. 2015](#ref-campello2015hierarchical)) and can be visualized with the
plot method for `hclust` objects from the stats package:

``` r

plot(cl$hc, main="HDBSCAN* Hierarchy")
```

![](hdbscan_files/figure-html/unnamed-chunk-4-1.png)

## Cutting the HDBSCAN\* hierarchy

A global cut of the HDBSCAN\* hierarchy at height \\\varepsilon\\ is
equivalent to running DBSCAN\* (DBSCAN ([Ester et al.
1996](#ref-ester1996density)) without border points) with
\\\varepsilon\\ and the same \\minPts\\. We can verify this empirically.
[`stats::cutree()`](https://rdrr.io/r/stats/cutree.html) does not label
singletons as noise, so the function below assigns noise (cluster id 0)
to all points whose core distance exceeds \\\varepsilon\\. The
clusterings are then compared across all cut heights.

``` r

cl <- hdbscan(moons, minPts = 5)
check <- rep(FALSE, nrow(moons)-1)
core_dist <- kNNdist(moons, k=5-1)

## cutree doesn't distinguish noise as 0, so we make a new method to do it manually 
cut_tree <- function(hcl, eps, core_dist){
  cuts <- unname(cutree(hcl, h=eps))
  cuts[which(core_dist > eps)] <- 0 # Use core distance to distinguish noise
  cuts
}

eps_values <- sort(cl$hc$height, decreasing = TRUE)+.Machine$double.eps ## Machine eps for consistency between cuts
for (i in 1:length(eps_values)) { 
  cut_cl <- cut_tree(cl$hc, eps_values[i], core_dist)
  dbscan_cl <- dbscan(moons, eps = eps_values[i], minPts = 5, borderPoints = FALSE) # DBSCAN* doesn't include border points
  
  ## Use run length encoding as an ID-independent way to check ordering
  check[i] <- (all.equal(rle(cut_cl)$lengths, rle(dbscan_cl$cluster)$lengths) == "TRUE")
}
print(all(check == TRUE))
#> [1] TRUE
```

## Simplified cluster tree

The full HDBSCAN\* hierarchy becomes unwieldy for larger datasets
because every observation is a leaf. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
`hdbscan` objects instead shows the simplified (condensed) cluster tree
(see ([R. J. Campello et al. 2013](#ref-campello2013density); [Campello
et al. 2015](#ref-campello2015hierarchical))), which displays
**cluster-wide** changes over all values of \\\varepsilon\\. It is the
default visualization:

``` r

 plot(cl)
```

![](hdbscan_files/figure-html/unnamed-chunk-6-1.png)

The color gradient can be changed,

``` r

 plot(cl, gradient = c("yellow", "orange", "red", "blue"))
```

![](hdbscan_files/figure-html/unnamed-chunk-7-1.png)

the widths scaled to the output device,

``` r

plot(cl, gradient = c("purple", "blue", "green", "yellow"), scale=1.5)
```

![](hdbscan_files/figure-html/unnamed-chunk-8-1.png)

and the clusters selected for the flat solution (those with maximal
stability ([R. J. G. B. Campello et al.
2013](#ref-campello2013framework))) can be outlined:

``` r

plot(cl, gradient = c("purple", "blue", "green", "yellow"), show_flat = TRUE)
```

![](hdbscan_files/figure-html/unnamed-chunk-9-1.png)

## Cluster stability scores

The stability scores are indexed by the cluster labels of the condensed
tree. These labels differ from the cluster ids in the `cluster`
component. The scores are the stability values *before* the bottom-up
traversal of the tree that updates them based on the stability of the
child clusters.

``` r

print(cl$cluster_scores)
#>         1         2         3 
#>  45.62762  90.86559 110.70613
```

The membership “probabilities” of the individual points are stored in
`membership_prob`. They are derived from the core distances and are not
probabilities in a statistical sense.

``` r

  head(cl$membership_prob)
#> [1] 0.4354753 0.2893287 0.4778663 0.4035933 0.4574012 0.4904582
```

They can be used to visualize the degree of cluster membership, for
example, by mapping it to the transparency of the points.

``` r

  plot(moons, col=cl$cluster+1, pch=21, asp = 1)
  colors <- mapply(function(col, i) adjustcolor(col, alpha.f = cl$membership_prob[i]), 
                   palette()[cl$cluster+1], seq_along(cl$cluster))
  points(moons, col=colors, pch=20)
```

![](hdbscan_files/figure-html/membership-1.png)

## Global-local outlier score from hierarchies

The Global-Local Outlier Score from Hierarchies (GLOSH) ([Campello et
al. 2015](#ref-campello2015hierarchical)) assigns an outlier score to
each point based on both local *and* global properties of the hierarchy.
The scores are available in the `outlier_scores` component. In the plot
below, the opacity of a point represents its outlier score, and the ten
points with the highest scores are labeled.

**Note:** GLOSH is computed from the hierarchy. It is not simply the
complement of the membership probabilities, which are based on the core
distances of the points within the selected clusters. Noise points
(points not assigned to any cluster) are taken into account in the
definition of an outlier.

``` r

  top_outliers <- order(cl$outlier_scores, decreasing = TRUE)[1:10]
  colors <- mapply(function(col, i) adjustcolor(col, alpha.f = cl$outlier_scores[i]), 
                   palette()[cl$cluster+1], seq_along(cl$cluster))
  plot(moons, col=colors, pch=20, asp = 1)
  text(moons[top_outliers, ], labels = top_outliers, pos=3)
```

![](hdbscan_files/figure-html/glosh-1.png)

## A larger example

A larger dataset illustrates the advantages of HDBSCAN more clearly. The
`DS3` dataset was published as a benchmark for the Chameleon clustering
algorithm ([Karypis et al. 1999](#ref-karypis1999chameleon)). Its shapes
are easy to identify visually, but many clustering algorithms fail to
recover them.

``` r

data("DS3")
plot(DS3, pch=20, cex=0.25)
```

![](hdbscan_files/figure-html/unnamed-chunk-12-1.png)

With `minPts = 25`, HDBSCAN finds the 6 clusters in the data:

``` r

cl2 <- hdbscan(DS3, minPts = 25)
cl2
#> HDBSCAN clustering for 8000 objects.
#> Parameters: minPts = 25
#> The clustering contains 6 cluster(s) and 814 noise points.
#> 
#>    0    1    2    3    4    5    6 
#>  814 1789 1656  924  614  618 1585 
#> 
#> Available fields: cluster, minPts, coredist, cluster_scores,
#>                   membership_prob, outlier_scores, hc
```

As before, we mark noise points and map the membership probabilities to
opacity.

``` r

  plot(DS3, col=cl2$cluster+1, 
       pch=ifelse(cl2$cluster == 0, 8, 1), # Mark noise as star
       cex=ifelse(cl2$cluster == 0, 0.5, 0.75), # Decrease size of noise
       xlab=NA, ylab=NA)
  colors <- sapply(1:length(cl2$cluster), 
                   function(i) adjustcolor(palette()[(cl2$cluster+1)[i]], alpha.f = cl2$membership_prob[i]))
  points(DS3, col=colors, pch=20)
```

![](hdbscan_files/figure-html/unnamed-chunk-14-1.png)

The simplified cluster tree is particularly useful for larger datasets:

``` r

  plot(cl2, scale = 3, gradient = c("purple", "orange", "red"), show_flat = TRUE)
```

![](hdbscan_files/figure-html/unnamed-chunk-15-1.png)

## Performance

The computationally intensive steps of HDBSCAN are implemented in C++
using Rcpp. Core distances are computed with a k-d tree based
k-nearest-neighbor search. For a data matrix,
[`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
then constructs the MST of the mutual reachability graph with Prim’s
algorithm and computes the (Euclidean) mutual reachability distances on
the fly (see
[`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)).
The \\n \times n\\ distance matrix is never stored, so memory use is
\\O(nd)\\ for \\n\\ points in \\d\\ dimensions. The running time is
still quadratic in \\n\\.

If a `dist` object is supplied instead of a data matrix, its distances
are used directly. This supports other distance measures, but requires
\\O(n^2)\\ memory.

## References

Campello, Ricardo J. G. B., Davoud Moulavi, Arthur Zimek, and Jörg
Sander. 2013. “A Framework for Semi-Supervised and Unsupervised Optimal
Extraction of Clusters from Hierarchies.” *Data Mining and Knowledge
Discovery* 27 (3): 344–71. <https://doi.org/10.1007/s10618-013-0311-4>.

Campello, Ricardo JGB, Davoud Moulavi, and Jörg Sander. 2013.
“Density-Based Clustering Based on Hierarchical Density Estimates.”
*Pacific-Asia Conference on Knowledge Discovery and Data Mining*,
160–72. <https://doi.org/10.1007/978-3-642-37456-2_14>.

Campello, Ricardo JGB, Davoud Moulavi, Arthur Zimek, and Joerg Sander.
2015. “Hierarchical Density Estimates for Data Clustering,
Visualization, and Outlier Detection.” *ACM Transactions on Knowledge
Discovery from Data (TKDD)* 10 (1): 5.
<https://doi.org/10.1145/2733381>.

Ester, Martin, Hans-Peter Kriegel, Jörg Sander, Xiaowei Xu, et al. 1996.
“A Density-Based Algorithm for Discovering Clusters in Large Spatial
Databases with Noise.” *Proceedings of 2nd International Conference on
Knowledge Discovery and Data Mining (KDD-96)*, 226–31.
<https://dl.acm.org/doi/10.5555/3001460.3001507>.

Hahsler, Michael, Matthew Piekenbrock, and Derek Doran. 2019. “dbscan:
Fast Density-Based Clustering with R.” *Journal of Statistical Software*
91 (1): 1–30. <https://doi.org/10.18637/jss.v091.i01>.

Karypis, George, Eui-Hong Han, and Vipin Kumar. 1999. “Chameleon:
Hierarchical Clustering Using Dynamic Modeling.” *Computer* 32 (8):
68–75. <https://doi.org/10.1109/2.781637>.
