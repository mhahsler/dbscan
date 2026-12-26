# Outlier Detection with Package dbscan

The **dbscan** package ([Hahsler et al. 2019](#ref-hahsler2019dbscan))
provides several related approaches to unsupervised outlier detection:

- [`pointdensity()`](https://michael.hahsler.net/dbscan/reference/pointdensity.md)
  finds observations in low-density regions;
- [`lof()`](https://michael.hahsler.net/dbscan/reference/lof.md)
  compares the density around an observation with the densities around
  its neighbors; and
- [`glosh()`](https://michael.hahsler.net/dbscan/reference/glosh.md)
  uses a density hierarchy to find both local and global outliers. The
  same GLOSH scores are returned by
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).

These functions return an outlier *score* for every observation, not a
final yes/no decision. This distinction is useful because the number and
cost of false alarms depend on the application. Scores can be ranked for
inspection or combined with a threshold chosen using domain knowledge or
labeled validation data.

## Example data

We create two groups with different densities and add eight unusual
points. The labels are retained only so that the behavior of the methods
can be illustrated; outlier labels are normally not available.

``` r

set.seed(4)

regular <- rbind(
  cbind(rnorm(100, -1, 0.30), rnorm(150, 0, 0.30)),
  cbind(rnorm(100,  2, 0.65), rnorm(150, 0, 0.65))
)
#> Warning in cbind(rnorm(100, -1, 0.3), rnorm(150, 0, 0.3)): number of rows of
#> result is not a multiple of vector length (arg 1)
#> Warning in cbind(rnorm(100, 2, 0.65), rnorm(150, 0, 0.65)): number of rows of
#> result is not a multiple of vector length (arg 1)
outliers <- rbind(
  c(-3.0,  2.4), c( 0.0,  2.9), c(4.5,  2.7), c(5.0,  0.0),
  c(-3.1, -2.3), c(-0.1, -2.8), c(2.3, -3.1), c(4.6, -2.4)
)
x <- rbind(regular, outliers)
known_outlier <- seq_len(nrow(x)) > nrow(regular)
cl <- c(rep(1:2, each = nrow(regular)/2), rep(0L, nrow(outliers)))

clplot(x, cl = cl, main = "Example data")
```

![](outlier_files/figure-html/data-1.png)

All methods in this vignette are distance based. Variables should
therefore be on comparable scales. For measurements in different units,
a common starting point is `scale(x)`, provided that giving the
variables equal variance makes sense for the application. Missing and
non-finite values need to be handled before calculating scores.

The following helper displays a score by mapping larger values to larger
circles. It also labels the observations with the eight largest scores.
The circle size grows from the median score (smallest circle) to the
score of the eighth largest observation (largest circle). Using these
anchors instead of the minimum and maximum keeps a few extreme values,
which are common for scores like LOF, from making all other circles look
alike. Squaring the scaled value emphasizes the largest scores.

``` r

plot_scores <- function(x, score, n = 8, ...) {
  top <- order(score, decreasing = TRUE)[seq_len(n)]

  # scale between the median and the n-th largest score
  lo <- median(score)
  hi <- score[top[n]]
  scaled <- if (hi > lo) pmin(pmax((score - lo) / (hi - lo), 0), 1) else 0 * score
  size <- 0.4 + 2.6 * scaled^2

  plot(x, pch = 19, col = "grey65",
       xlab = "x1", ylab = "x2", ...)
  points(x, pch = 1, col = "red3", cex = size, lwd = 1.5)
  text(x[top, , drop = FALSE], labels = top, pos = 3, cex = 0.7)
  invisible(top)
}
```

## Methods

### Low point density

[`pointdensity()`](https://michael.hahsler.net/dbscan/reference/pointdensity.md)
counts observations inside a fixed-radius neighborhood. The count
includes the query point itself, so its minimum is one. Small counts
indicate isolated observations.

We need to define the radius `eps`. A small radius marks more points as
isolated, while a large radius can hide small-scale anomalies. Plotting
the sorted distances to the nearest neighbors provide a useful
diagnostic for the range of plausible radii.

``` r

kNNdistplot(x, minPts = 5)
abline(h = 0.6, col = "red3", lty = 2)
```

![](outlier_files/figure-html/density-scale-1.png) Outliers are to the
right side of the plot with large NN distances. `eps` should be chosen
right above the knee where the NN distances start to explode. We then
use the found `eps` value for `point_density()`.

``` r

frequency <- pointdensity(x, eps = 0.7, type = "frequency")
summary(frequency)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    1.00   39.75   64.50   76.21  124.00  145.00

# Reverse the sign so that larger values consistently mean more unusual.
density_score <- -frequency
plot_scores(x, density_score, main = "Low fixed-radius density", asp = 1)
```

![](outlier_files/figure-html/point-density-1.png)

The `type` argument can also return a uniform-kernel density estimate
with `type = "density"` or a Gaussian-kernel estimate with
`type = "gaussian"`. For ranking observations, the frequency and
uniform-density results give the same ordering when calculated with the
same `eps`.

Using a single fixed radius implies a *global* density level.
Consequently, valid observations from a sparse group can receive lower
counts than observations from a dense group. This is where a local score
such as LOF can be preferable.

### Local Outlier Factor (LOF)

LOF ([Breunig et al. 2000](#ref-breunig2000lof)) compares the local
reachability density of an observation with those of its nearest
neighbors. Values near 1 mean that an observation has density similar to
its neighbors. Values substantially larger than 1 indicate a lower local
density and stronger evidence of an outlier.

``` r

lof_score <- lof(x, minPts = 5)
summary(lof_score)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8632  0.9981  1.0577  1.2883  1.2120 17.2268
plot_scores(x, lof_score, main = "Local Outlier Factor (minPts = 5)", asp = 1)
```

![](outlier_files/figure-html/lof-1.png)

`minPts` includes the observation itself and controls the neighborhood
size. Smaller values emphasize very local deviations and may produce
variable scores. Larger values smooth over a wider neighborhood and may
miss anomalies inside small groups.

There is no universal LOF cutoff. A threshold such as 1.5 or 2 is
sometimes used as a screening rule, but its meaning changes with the
data and `minPts`.

``` r

which(lof_score> 2)
#>  [1]  10 105 181 201 232 235 301 302 303 304 305 306 307 308
```

We see that more than the eight outliers reach a LOF score larger than
2.

### Global-Local Outlier Score from Hierarchies (GLOSH)

GLOSH ([Campello et al. 2015](#ref-campello2015hierarchical)) uses a
hierarchy of density levels (related to HDBSCAN) rather than one fixed
neighborhood comparison. Scores close to 1 indicate stronger outlier
evidence, while scores close to 0 indicate points that persist in a
dense part of the hierarchy.

``` r

glosh_score <- glosh(x, k = 5)
summary(glosh_score)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.2130  0.5022  0.4525  0.6857  0.9842
plot_scores(x, glosh_score, main = "GLOSH (k = 5)")
```

![](outlier_files/figure-html/glosh-1.png)

[`glosh()`](https://michael.hahsler.net/dbscan/reference/glosh.md) can
also score an existing `hclust` object. This permits other hierarchies
to be explored, although the resulting scores depend on the linkage used
to construct that hierarchy.

``` r

hc <- hclust(dist(x), method = "single")
glosh_from_hierarchy <- glosh(hc, k = 5)
summary(glosh_from_hierarchy)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.3732  0.7210  0.6174  0.9516  0.9988
plot_scores(x, glosh_from_hierarchy, main = "GLOSH (single-link HC, k = 5)")
```

![](outlier_files/figure-html/glosh-hclust-1.png)

## Turning scores into candidates

When the expected number of anomalies is known, the highest-ranked
observations provide a simple candidate set. Here, choosing eight is
justified only because the simulation contains eight planted outliers.

``` r

top_n <- function(score, n)
  order(score, decreasing = TRUE)[seq_len(n)]

candidates <- data.frame(
  pointdensity = top_n(density_score, 8),
  LOF = top_n(lof_score, 8),
  GLOSH = top_n(glosh_score, 8)
)
candidates
#>   pointdensity LOF GLOSH
#> 1          232 301   301
#> 2          301 305   305
#> 3          302 308   303
#> 4          303 303   308
#> 5          304 306   302
#> 6          305 307   306
#> 7          306 302   307
#> 8          307 232   304

# Evaluation is possible because this simulated example has labels.
sapply(candidates, function(i) sum(known_outlier[i]))
#> pointdensity          LOF        GLOSH 
#>            7            7            8
```

For real data, useful alternatives include reviewing a manageable upper
tail, choosing a threshold from labeled validation data, or selecting a
cutoff based on the cost of investigation and false alarms. Quantiles
specify how many observations to flag, but do not establish that those
observations truly are outliers.

## Noise points in DBSCAN

DBSCAN assigns cluster label `0` to observations that are not reachable
by a core points with at least `minPts` many points in its `eps`
neighborhood. These *noise points* are often useful outlier candidates,
but the label is a consequence of the chosen `eps` and `minPts` and
provides no ranking.

``` r

db <- dbscan(x, eps = 0.7, minPts = 5, borderPoints = TRUE)
table(noise = db$cluster == 0, known_outlier)
#>        known_outlier
#> noise   FALSE TRUE
#>   FALSE   299    0
#>   TRUE      1    8

clplot(x, db, main = "DBSCAN noise points")
```

![](outlier_files/figure-html/dbscan-noise-1.png)

``` r


which(db$cluster == 0)
#> [1] 232 301 302 303 304 305 306 307 308
```

The noise points are marked by an x.

A noise point may simply belong to a legitimate sparse group, and an
unusual point near a cluster can be assigned as a border point. Use
DBSCAN noise when that density-based definition matches the application;
use LOF or GLOSH when a ranked measure of unusualness is needed.

## Practical workflow

1.  Select relevant numeric features and scale them when appropriate.
2.  Decide whether unusualness should be global, local, or hierarchical.
3.  Calculate scores over plausible neighborhood sizes.
4.  Inspect score distributions, spatial plots or profiles of top-ranked
    rows, and the stability of the ranking.
5.  Choose an operational cutoff using domain costs or labeled
    validation data.
6.  Refit and revalidate as the data distribution changes.

Nearest-neighbor methods become less discriminating in very high
dimensions. Feature selection or a domain-appropriate dimension
reduction can help, but the complete preprocessing and scoring procedure
should be validated together to avoid interpreting artifacts as
anomalies.

## References

Breunig, Markus M., Hans-Peter Kriegel, Raymond T. Ng, and Jörg Sander.
2000. “LOF: Identifying Density-Based Local Outliers.” *ACM SIGMOD
Record* (New York, NY, USA) 29 (2): 93–104.
<https://doi.org/10.1145/335191.335388>.

Campello, Ricardo JGB, Davoud Moulavi, Arthur Zimek, and Joerg Sander.
2015. “Hierarchical Density Estimates for Data Clustering,
Visualization, and Outlier Detection.” *ACM Transactions on Knowledge
Discovery from Data (TKDD)* 10 (1): 5.
<https://doi.org/10.1145/2733381>.

Hahsler, Michael, Matthew Piekenbrock, and Derek Doran. 2019. “dbscan:
Fast Density-Based Clustering with R.” *Journal of Statistical Software*
91 (1): 1–30. <https://doi.org/10.18637/jss.v091.i01>.
