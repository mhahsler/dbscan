# Using dbscan from Python

This vignette shows how to use **dbscan** ([Hahsler et al.
2019](#ref-hahsler2019dbscan)) from Python.

## Setup

### Python

You need Python 3.9 or newer and install the packages **numpy**,
**pandas**, **matplotlib** and **rpy2**. For example via the shell in
your active environment:

``` bash
pip install numpy pandas rpy2
```

### R

You need R on your system and install the packages: **dbscan** ([Hahsler
et al. 2019](#ref-hahsler2019dbscan)). You can install it from Python
using:

``` python
import rpy2.robjects as ro
from rpy2.robjects import packages

packname = 'dbscan'
utils = packages.importr('utils')
utils.chooseCRANmirror(ind=1) # Select the first mirror
#> <rpy2.rinterface_lib.sexp.NULLType object at 0x7ffa8c3060d0> [0]

if not packages.isinstalled(packname):
  print("Installing: ", packname)
  utils.install_packages(packname)
```

## Running a small example

You can run this code from a Jupyter Notebook, e.g., via [Google
Colab](https://colab.research.google.com/), or as a Python script.

**rpy2** provides automatic conversion between Python and R objects.

``` python
import pandas as pd
import numpy as np
import rpy2.robjects as ro
from rpy2.robjects import packages
from rpy2.robjects import pandas2ri
from rpy2.robjects import numpy2ri

# Load dbscan package
dbscan = packages.importr("dbscan")

# Prepare data.
iris = pd.read_csv(
    "https://archive.ics.uci.edu/ml/machine-learning-databases/iris/iris.data",
    header=None,
    names=["SepalLength", "SepalWidth", "PetalLength", "PetalWidth", "Species"],
)
iris_numeric = iris[["SepalLength", "SepalWidth", "PetalLength", "PetalWidth"]]

# Use automatic Python <-> R conversion
conversion_rules = ro.default_converter + pandas2ri.converter + numpy2ri.converter
with conversion_rules.context():
    db = dbscan.dbscan(iris_numeric, eps=0.5, minPts=5)

print(dict(zip(db.names(), db)))
#> {np.str_('cluster'): array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
#>        1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1,
#>        1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 0, 2, 2, 0, 2, 2, 2, 2, 2,
#>        2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 2, 2, 2, 0, 2, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 0, 0, 2, 0, 0,
#>        2, 2, 2, 2, 2, 2, 2, 0, 0, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2], dtype=int32), np.str_('eps'): array([0.5]), np.str_('minPts'): array([5], dtype=int32), np.str_('metric'): array(['euclidean'], dtype='<U9'), np.str_('borderPoints'): <rpy2.robjects.vectors.BoolVector object at 0x7ffa8c49cad0> [10]
#> R classes: ('logical',)
#> [       1]}
```

The resulting bdscan object can be converted into a Python `dict`.

The cluster assignment vector can also be directly extracted:

``` python
labels = db.getbyname("cluster")
labels
#> array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
#>        1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1,
#>        1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 0, 2, 2, 0, 2, 2, 2, 2, 2,
#>        2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 2, 2, 2, 0, 2, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 0, 0, 2, 0, 0,
#>        2, 2, 2, 2, 2, 2, 2, 0, 0, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2], dtype=int32)
```

Cluster label `0` identifies noise; positive integers identify clusters.

Plot the clustering with matplotlib, showing noise points in gray:

``` python
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6, 4.5))
noise = labels == 0
ax.scatter(
    iris_numeric.loc[noise, "PetalLength"],
    iris_numeric.loc[noise, "PetalWidth"],
    c="lightgray", marker="x", label="noise",
)
scatter = ax.scatter(
    iris_numeric.loc[~noise, "PetalLength"],
    iris_numeric.loc[~noise, "PetalWidth"],
    c=labels[~noise], cmap="tab10", vmin=0, vmax=9,
)
ax.legend(
    *scatter.legend_elements(), title="cluster", loc="upper left"
)
ax.set_xlabel("Petal length")
ax.set_ylabel("Petal width")
ax.set_title("DBSCAN clustering of the iris data")
plt.show()
```

![Scatter plot of petal length and petal width colored by DBSCAN
cluster; noise points are
gray.](python_files/figure-html/unnamed-chunk-5-1.png)

## References

Hahsler, Michael, Matthew Piekenbrock, and Derek Doran. 2019. “dbscan:
Fast Density-Based Clustering with R.” *Journal of Statistical Software*
91 (1): 1–30. <https://doi.org/10.18637/jss.v091.i01>.
