# Using dbscan with tidyverse

The **dbscan** package ([Hahsler et al. 2019](#ref-hahsler2019dbscan))
provides
[`tidy()`](https://michael.hahsler.net/dbscan/reference/dbscan_tidiers.md),
[`augment()`](https://michael.hahsler.net/dbscan/reference/dbscan_tidiers.md),
and
[`glance()`](https://michael.hahsler.net/dbscan/reference/dbscan_tidiers.md)
methods for its clustering algorithms, making them easy to use with
tidyverse, ggplot2, and
[tidymodels](https://www.tidymodels.org/learn/statistics/k-means/).

Load the packages and prepare the numeric variables from the iris data:

``` r

library(dbscan)
library(tidyverse)

x <- iris[, 1:4] %>% scale()
db <- x %>% dbscan(eps = 1.0, minPts = 5)
```

Get cluster statistics as a tibble:

``` r

tidy(db)
#> # A tibble: 3 × 3
#>   cluster  size noise
#>   <fct>   <int> <lgl>
#> 1 0           3 TRUE 
#> 2 1          49 FALSE
#> 3 2          98 FALSE
```

The tidier
[`augment()`](https://michael.hahsler.net/dbscan/reference/dbscan_tidiers.md)
can be used to combine the clustering with the dataset which is useful
for visualization.

``` r

augment(db, x)
#> # A tibble: 150 × 6
#>    Sepal.Length Sepal.Width Petal.Length Petal.Width .cluster noise
#>           <dbl>       <dbl>        <dbl>       <dbl> <fct>    <lgl>
#>  1       -0.898      1.02          -1.34       -1.31 1        FALSE
#>  2       -1.14      -0.132         -1.34       -1.31 1        FALSE
#>  3       -1.38       0.327         -1.39       -1.31 1        FALSE
#>  4       -1.50       0.0979        -1.28       -1.31 1        FALSE
#>  5       -1.02       1.25          -1.34       -1.31 1        FALSE
#>  6       -0.535      1.93          -1.17       -1.05 1        FALSE
#>  7       -1.50       0.786         -1.34       -1.18 1        FALSE
#>  8       -1.02       0.786         -1.28       -1.31 1        FALSE
#>  9       -1.74      -0.361         -1.34       -1.31 1        FALSE
#> 10       -1.14       0.0979        -1.28       -1.44 1        FALSE
#> # ℹ 140 more rows
```

Visualize the clustering with ggplot2.

``` r

augment(db, x) %>%
  ggplot(aes(x = Petal.Length, y = Petal.Width)) +
  geom_point(aes(color = .cluster, shape = noise)) +
  scale_shape_manual(values = c(19, 4))
```

![DBSCAN clusters in the iris
data](tidyverse_files/figure-html/plot-1.png)

[`scale_shape_manual()`](https://ggplot2.tidyverse.org/reference/scale_manual.html)
sets the point symbols to filled circles for regular points and x for
noise points.

## References

Hahsler, Michael, Matthew Piekenbrock, and Derek Doran. 2019. “dbscan:
Fast Density-Based Clustering with R.” *Journal of Statistical Software*
91 (1): 1–30. <https://doi.org/10.18637/jss.v091.i01>.
