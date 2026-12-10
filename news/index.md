# Changelog

## dbscan 1.3.1 (unreleased)

### New features

- Added the dataset `clusterable_data` (2309 2-d points), the example
  data from the HDBSCAN documentation on soft clustering.
- Added the dataset `epsilon_data` (118 2-d points with clusters of
  various densities) from Malzer and Baum (2020). It replaces the data
  that was typed into the HDBSCAN(e) example of
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md).
- Added
  [`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md)
  to calculate the matrix of pairwise OPTICS reachability distances.
- [`mst_dist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  was renamed to
  [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  since it returns the single-linkage hierarchy of the MST as an
  `hclust` object.
  [`mst_dist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  still works but is deprecated.
- [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  now also accepts a square distance matrix, including an asymmetric one
  like the result of
  [`reachdist()`](https://michael.hahsler.net/dbscan/reference/coredist.md).

### Changes

- **HDBSCAN**
  - [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
    gained the parameter `min_cluster_size` (default: `minPts`) to
    decouple the minimum cluster size used for stability calculation
    from
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
    `hdbscan` objects gained the parameter `yscale` to show the y-axis
    of the condensed tree as `"eps"` (default) or as `"lambda"` (1/eps).
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
    `hdbscan` objects now shows a color bar that maps the colors of the
    condensed tree to the number of points in a cluster. The default for
    `gradient` is now the viridis palette.
  - The `scale` parameter of
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
    `hdbscan` objects now defaults to 1 (numeric). The value `"suggest"`
    is deprecated and is treated as 1.

### Bug fixes

- Fixed integer overflow when indexing long `dist` objects (more than
  46,340 objects) reported by nicoleannarogowski.
  [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
  and
  [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  on a `dist` object,
  [`dbcv()`](https://michael.hahsler.net/dbscan/reference/dbcv.md), and
  [`GLOSH()`](https://michael.hahsler.net/dbscan/reference/glosh.md)
  could silently return wrong results or crash with a segmentation fault
  because the position in the lower-triangle distance vector was
  computed in 32-bit integers.
  [`mst_hclust()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
  now also checks that the length of the `dist` object matches its size.

## dbscan 1.3.0 (2026-11-15)

CRAN release: 2026-11-17

### Changes

- **ANN:**
  - Added RAII model for ANN. ANN searches now release point storage,
    trees, and search buffers automatically when C++ exceptions or user
    interrupts unwind a call.
  - Added `search = "bdtree"` (box-decomposition tree) as a nearest
    neighbor search option for
    [`kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.md),
    [`frNN()`](https://michael.hahsler.net/dbscan/reference/frNN.md),
    [`sNN()`](https://michael.hahsler.net/dbscan/reference/sNN.md) and
    the functions using them and added the `shrinkRule` parameter
    (`"none"`, `"simple"`, `"centroid"`, `"suggest"`) to
    [`kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.md),
    [`frNN()`](https://michael.hahsler.net/dbscan/reference/frNN.md) and
    [`sNN()`](https://michael.hahsler.net/dbscan/reference/sNN.md) to
    control how the box-decomposition tree is built.
- **HDBSCAN**
  - New
    [`mst_dist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
    (single-linkage hierarchy of the minimum spanning tree of a `dist`
    object as an `hclust` object) and
    [`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
    (MST of the mutual reachability graph computed directly from a data
    matrix and `minPts`).
  - [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
    with a data matrix now builds the minimum spanning tree with
    [`mst_mrdist()`](https://michael.hahsler.net/dbscan/reference/mst_hclust.md)
    avoiding creating a full distance matrix.
  - [`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md)
    gained the argument `cluster_selection_epsilon` (as in
    [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md))
    and now also accepts the result of
    [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
    as `x`.
  - [`hdbscan()`](https://michael.hahsler.net/dbscan/reference/hdbscan.md)
    now records `minPts` in its `hc` component.
    [`extractFOSC()`](https://michael.hahsler.net/dbscan/reference/extractFOSC.md)
    uses it as the default for `minPts`.
- **OPTICS**
  - The default `eps = Inf` uses now an unlimited neighborhood and gives
    the complete reachability structure. This changes the previous
    behavior where an imperfect heuristic was used to determine a
    suitable value for `eps`.
  - optics() now gives a warning if a finite `eps` results in undefined
    reachability distances.
  - Ties in the reachability distance are now broken in favor of the
    point with the lower id (row number), following the current ELKI
    implementation. The `predecessor` component also is now consistent
    with ELKI 0.8.0.
  - extractXi(): The implementation was updated to follow the OPTICS Xi
    cluster extraction in ELKI 0.8.0 (Schubert and Gertz, 2018).
- **kNN search**
  - [`sNN()`](https://michael.hahsler.net/dbscan/reference/sNN.md) now
    gives an informative error if `k` is missing and `x` is not a kNN
    object, and the error for `kt > k` now says “at most k”.
  - [`sort()`](https://rdrr.io/r/base/sort.html) for `frNN` objects:
    `decreasing = TRUE` now sorts by decreasing distance for objects
    that were already sorted.
  - [`sort()`](https://rdrr.io/r/base/sort.html) for `sNN` objects:
    `decreasing = FALSE` now sorts by increasing number of shared
    neighbors for objects that were already sorted (ties are broken by
    increasing id).
  - [`kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.md):
    `sort = FALSE` now returns unsorted results (`$sort` is `FALSE`) and
    `sort = TRUE` breaks ties in distance by id.
    `sort(x, decreasing = TRUE)` now sorts by decreasing distance for
    objects that were already sorted.
- **Plotting**
  - All plot functions now consistently pass on … to the underlying plot
    function from graphics.
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
    `reachability` objects gained the arguments `hide_first` (do not
    draw the undefined first reachability distance) and `type`.
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
    `optics` objects gained the argument `col` and no longer has the
    unused arguments `cluster` and `predecessor`.
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for `kNN`,
    `frNN` and `sNN` objects now projects data with more than two
    columns onto the first two principal components (using
    [`prcomp()`](https://rdrr.io/r/stats/prcomp.html)) instead of
    showing only the first two columns. Axis labels can be set with
    `xlab` and `ylab`.
  - [`kNNdistplot()`](https://michael.hahsler.net/dbscan/reference/kNNdist.md)
    gained the arguments `type`, `xlab`, `ylab`, and `kNNdist_param` (a
    list passing additional arguments, e.g., k-d tree parameters, on to
    [`kNNdist()`](https://michael.hahsler.net/dbscan/reference/kNNdist.md)).
    `...` now passes graphical parameters on to
    [`plot.default()`](https://rdrr.io/r/graphics/plot.default.html) (or
    [`matplot()`](https://rdrr.io/r/graphics/matplot.html) for several
    values of `k`) instead of to
    [`kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.md).
  - [`hullplot()`](https://michael.hahsler.net/dbscan/reference/hullplot.md)
    and
    [`clplot()`](https://michael.hahsler.net/dbscan/reference/hullplot.md)
    label the axes with the principal components (and the variance they
    explain) when the data is projected. Axis labels can be set with
    `xlab` and `ylab`.
- **Sanitizer:** Added sanitizer runs (skipped on CRAN).

### Bugfixes

- kNN.cpp: Keep the k nearest hits in kNN_int when the query point is
  not among them (by Kevin Ushey).

## dbscan 1.2.7 (2026-10-04)

CRAN release: 2026-10-05

### Changes

- Raised required R version to 4.3.0 to guarantee C++17 support.
- Parameter and return value validation is now consistent and strict.

### Bugfixes

- clplot() now passes … on to plot() (by m-muecke)
- hdbscan() and predict() for hdbscan objects now always return integer
  cluster assignments (by m-muecke)
- OPTICS: Fixed calculation for epsilon when set to infinity.
- predict() for dbscan, optics, and hdbscan objects now works with
  single-column data (by m-muecke)

## dbscan 1.2.6 (2026-08-24)

CRAN release: 2026-08-25

### Changes

- Fixed many Typos (by m-muecke)
- Finish std::iota migration (bu m-muecke)

### Bugfixes

- kNN preserve \$dist when reducing k on an sNN object (by m-muecke)
- mst: avoid out-of-bounds write for the MST root node
- Optics: assign noise labels as integers when extractXi finds no
  clusters (by m-muecke)

## dbscan 1.2.5 (2026-06-08)

CRAN release: 2026-06-09

### Changes

- OPTICS defaults now to eps = Inf.
- Improvement of some man pages.

## dbscan 1.2.4 (2025-12-18)

CRAN release: 2025-12-19

### Bugfixes

- dbscan now checks for matrices with 0 rows or 0 columns (reported by
  maldridgeepa).
- Fixed license information for the ANN library header files (reported
  by Charles Plessy).

## dbscan 1.2.3 (2025-08-20)

CRAN release: 2025-08-20

### Bugfixes

- plot.hdbscan gained parameters main, ylab, and leaflab (reported by
  nhward).

### Changes

- Fixed partial argument matches.

## dbscan 1.2.2 (2025-01-24)

CRAN release: 2025-01-26

### Changes

- Removed dependence on the /bits/stdc++.h header.

## dbscan 1.2.1 (2025-01-23)

CRAN release: 2025-01-24

### Changes

- Various refactoring by m-muecke

### New Features

- HDBSCAN gained parameter cluster_selection_epsilon to implement
  clusters selected from Malzer and Baum (2020).
- Functions ncluster() and nnoise() were added.
- hullplot now() marks noise as x.
- Added clplot().
- pointdensity now also accepts a dist object as input and has the new
  type “gaussian” to calculate a Gaussian kernel estimate.
- Added the DBCV index.

### Bugfixes

- extractFOCS: Fixed total_score.
- Rewrote minimal spanning tree code.

## dbscan 1.2-0 (2024-06-28)

CRAN release: 2024-06-28

### New Features

- dbscan has now tidymodels tidiers (glance, tidy, augment).
- kNNdistplot can now plot a range of k/minPts values.
- added stats::nobs methods for the clusterings.
- kNN and frNN now contains the used distance metric.

### Changes

- dbscan component dist was renamed to metric.
- Removed redundant sort in kNNdistplot (reported by Natasza Szczypien).
- Refactoring use anyNA(x) instead of any(is.na(x)) and many more (by
  m-muecke).
- Reorganized the C++ source code.
- README now uses bibtex.
- Tests use now testthat edition 3 (m-muecke).

## dbscan 1.1-12 (2023-11-28)

CRAN release: 2023-11-28

### Bugfixes

- point_density checks now for missing values (reported by soelderer).
- Removed C++11 specification.
- ANN.cpp: fixed Rprintf warning.

## dbscan 1.1-11 (2022-10-26)

CRAN release: 2022-10-27

### New Features

- kNNdistplot gained parameter minPts.
- dbscan now retains information on distance method and border points.
- HDBSCAN now supports long vectors to work with larger distance
  matrices.
- conversion from dist to kNN and frNN is now more memory efficient. It
  does no longer coerce the dist object into a matrix of double the
  size, but extract the distances directly from the dist object.
- Better description of how predict uses only Euclidean distances and
  more error checking.
- The package now exports a new generic for as.dendrogram().

### Bugfixes

- is.corepoint() now uses the correct epsilon value (reported by Eng
  Aun).
- functions now check for cluster::dissimilariy objects which have class
  dist but missing attributes.

## dbscan 1.1-10 (2022-01-14)

CRAN release: 2022-01-15

### New Features

- is.corepoint() for DBSCAN.
- coredist() and mrdist() for HDBSCAN.
- find connected components with comps().

### Changes

- reachability plot now shows all undefined distances as a dashed line.

### Bugfixes

- memory leak in mrd calculation fixed.

## dbscan 1.1-9 (2022-01-10)

CRAN release: 2022-01-10

### Changes

- We use now roxygen2.

### New Features

- Added predict for hdbscan (as suggested by moredatapls)

## dbscan 1.1-8 (2021-04-26)

CRAN release: 2021-04-27

### Bugfixes

- LOF: fixed numerical issues with k-nearest neighbor distance on
  Solaris.

## dbscan 1.1-7 (2021-04-21)

CRAN release: 2021-04-22

### Bugfixes

- Fixed description of k in knndistplot and added minPts argument.
- Fixed bug for tied distances in lof (reported by sverchkov).

### Changes

- lof: the density parameter was changes to minPts to be consistent with
  the original paper and dbscan. Note that minPts = k + 1.

## dbscan 1.1-6 (2021-02-24)

CRAN release: 2021-02-26

### Improvements

- Improved speed of LOF for large ks (following suggestions by
  eduardokapp).
- kNN: results is now not sorted again for k-d tree queries which is
  much faster (by a factor of 10).
- ANN library: annclose() is now only called once when the package is
  unloaded. This is in preparation to support persistent k-d trees using
  external pointers.
- hdbscan lost parameter xdist.

### Bugfixes

- removed dependence on methods.
- fixed problem in hullplot for singleton clusters (reported by Fernando
  Archuby).
- GLOSH now also accepts data.frames.
- GLOSH returns now 0 instead of NaN if we have k duplicate points in
  the data.

## dbscan 1.1-5 (2019-10-22)

CRAN release: 2019-10-23

### New Features

- kNN and frNN gained parameter query to query neighbors for points not
  in the data.
- sNN gained parameter jp to decide if the shared NN should be counted
  using the definition by Jarvis and Patrick.

## dbscan 1.1-4 (2019-08-05)

CRAN release: 2019-08-05

### New Features

- kNNdist gained parameter all to indicate if a matrix with the distance
  to all nearest neighbors up to k should be returned.

### Bugfixes

- kNNdist now correctly returns the distances to the kth neighbor
  (reported by zschuster).
- dbscan: check eps and minPts parameters to avoid undefined results
  (reported by ArthurPERE).

## dbscan 1.1-3 (2018-11-12)

CRAN release: 2018-11-13

### Bugfixes

- pointdensity was double counting the query point (reported by Marius
  Hofert).

## dbscan 1.1-2 (2018-05-18)

CRAN release: 2018-05-19

### New Features

- OPTICS now calculates eps if it is omitted.

### Bugfixes

- Example now only uses igraph conditionally since it is unavailable on
  Solaris (reported by B. Ripley).

## dbscan 1.1-1 (2017-03-19)

CRAN release: 2017-03-19

### Bugfixes

- Fixed problem with constant name on Solaris in ANN code (reported
  by B. Ripley).

## dbscan 1.1-0 (2017-03-18)

CRAN release: 2017-03-19

### New Features

- HDBSCAN was added.
- extractFOSC (optimal selection of clusters for HDBSCAN) was added.
- GLOSH outlier score was added.
- hullplot uses now filled polygons as the default.
- hullplot now used PCA if the data has more than 2 dimensions.
- Added NN superclass for kNN and frNN with plot and with
  adjacencylist().
- Added shared nearest neighbor clustering as sNNclust() and sNN to
  calculate the number of shared nearest neighbors.
- Added pointdensity function.
- Unsorted kNN and frNN can now be sorted using sort().
- kNN and frNN now also accept kNN and frNN objects, respectively. This
  can be used to create a new kNN (frNN) with a reduced k or eps.
- Datasets added: DS3 and moon.

### Interface Changes

- Improved interface for dbscan() and optics(): … it now passed on to
  frNN.
- OPTICS clustering extraction methods are now called extractDBSCAN and
  extractXi.
- kNN and frNN are now objects with a print function.
- dbscan now also accepts a frNN object as input.
- jpclust and sNNclust now return a list instead of just the cluster
  assignments.

## dbscan 1.0-0 (2017-02-02)

CRAN release: 2017-02-02

### New Features

- The package has now a vignette.
- Jarvis-Patrick clustering is now available as jpclust().
- Improved interface for dbscan() and optics(): … is now passed on to
  frNN.
- OPTICS clustering extraction methods are now called extractDBSCAN and
  extractXi.
- hullplot uses now filled polygons as the default.
- hullplot now used PCA if the data has more than 2 dimensions.
- kNN and frNN are now objects with a print function.
- dbscan now also accepts a frNN object as input.

## dbscan 0.9-8 (2016-08-05)

CRAN release: 2016-08-06

### New Features

- Added hullplot to plot a scatter plot with added convex cluster hulls.
- OPTICS: added a predecessor correction step that is used by the ELKI
  implementation (Matt Piekenbrock).

### Bugfixes

- Fixed a memory problem in frNN (reported by Yilei He).

## dbscan 0.9-7 (2016-04-14)

CRAN release: 2016-04-14

- OPTICSXi is now implemented (thanks to Matt Piekenbrock).
- DBSCAN now also accepts MinPts (with a capital M) to be compatible
  with the fpc version.
- DBSCAN objects are now also of class db scan_fast to avoid clashes
  with fpc.
- DBSCAN and OPTICS have now predict functions.
- Added test for unhandled NAs.
- Fixed LOF for more than k duplicate points (reported by Samneet
  Singh).

## dbscan 0.9-6 (2015-12-14)

CRAN release: 2015-12-15

- OPTICS: fixed second bug reported by Di Pang
- all methods now also accept dist objects and have a search method
  “dist” which precomputes distances.

## dbscan 0.9-5 (2015-10-04)

CRAN release: 2015-10-05

- OPTICS: fixed bug with first observation reported by Di Pang
- OPTICS: clusterings can now be extracted using optics_cut

## dbscan 0.9-4 (2015-09-17)

CRAN release: 2015-09-17

- added tests (testthat).
- input data is now checked if it can safely be coerced into a numeric
  matrix (storage.mode double).
- fixed self matches in kNN and frNN (now returns the first NN
  correctly).

## dbscan 0.9-3 (2015-9-2)

CRAN release: 2015-09-03

- Added weights to DBSCAN.

## dbscan 0.9-2 (2015-08-11)

CRAN release: 2015-08-12

- Added kNN interface.
- Added frNN (fixed radius NN) interface.
- Added LOF.
- Added OPTICS.
- All algorithms check now for interrupt (CTRL-C/Esc).
- DBSCAN now returns a list instead of a numeric vector.

## dbscan 0.9-1 (2015-07-21)

CRAN release: 2015-07-23

- DBSCAN: Improved speed by avoiding repeated sorting of point ids.
- Added linear NN search option.
- Added fast calculation for kNN distance.
- fpc and microbenchmark are now used conditionally in the examples.

## dbscan 0.9-0 (2015-07-15)

CRAN release: 2015-07-16

- initial release
