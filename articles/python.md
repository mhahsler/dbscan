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
#> <rpy2.rinterface_lib.sexp.NULLType object at 0x7efddc375350> [0]

if not packages.isinstalled(packname):
  print("Installing: ", packname)
  utils.install_packages(packname)
```

## Running a small example

You can run this code from a Jupyter Notebook or as a Python script.

``` python
import pandas as pd
import numpy as np
import rpy2.robjects as ro
from rpy2.robjects import packages
from rpy2.robjects import pandas2ri

# Load dbscan package
dbscan = packages.importr("dbscan")

# Prepare data.
iris = pd.read_csv(
    "https://archive.ics.uci.edu/ml/machine-learning-databases/iris/iris.data",
    header=None,
    names=["SepalLength", "SepalWidth", "PetalLength", "PetalWidth", "Species"],
)
iris_numeric = iris[["SepalLength", "SepalWidth", "PetalLength", "PetalWidth"]]

# Convert the pandas data frame using local conversion rules.
conversion_rules = ro.default_converter + pandas2ri.converter
with conversion_rules.context():
    iris_r = ro.conversion.get_conversion().py2rpy(iris_numeric)

db = dbscan.dbscan(iris_r, eps=0.5, minPts=5)

print(db)
```

Extract the cluster assignment vector as a NumPy array:

``` python
labels = np.asarray(db.rx2("cluster"), dtype=int)
labels
#> array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
#>        1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1,
#>        1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 0, 2, 2, 0, 2, 2, 2, 2, 2,
#>        2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 2, 2, 2, 0, 2, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 0, 0, 2, 0, 0,
#>        2, 2, 2, 2, 2, 2, 2, 0, 0, 2, 2, 2, 0, 2, 2, 2, 2, 2, 2, 2, 2, 0,
#>        2, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2])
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
