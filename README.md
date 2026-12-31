# VegsoupForest

Random forests and penalized regression for [vegsoup](https://github.com/kardinal-eros/vegsoup).
The R package name is `vegsoupForest`; its model class and constructor are
`VegsoupForest`.

## Install from GitHub

First install `vegsoup` (0.3-24 or later). Binaries for macOS and Windows are
provided by [R-universe](https://kardinal-eros.r-universe.dev/vegsoup), they need
no compiler:

```r
install.packages("vegsoup", repos = c(
  "https://kardinal-eros.r-universe.dev", "https://cloud.r-project.org"))
```

Then install the package. `ranger` (0.18.0 or later) and `glmnet` are installed as well
if they are missing, and `upgrade = "never"` keeps the `vegsoup` that is already installed.
Without this argument `vegsoup` may be built from its GitHub sources, which needs
a Fortran compiler.:

```r
install.packages("remotes")
remotes::install_github("kardinal-eros/vegsoupforest", upgrade = "never")
```

## Basic workflow

```r
library(vegsoupForest)

data(barmstein, package = "vegsoup")
# Small demonstration only; replace this grouping with your reference classes.
x <- vegsoup::VegsoupPartition(
  barmstein, method = "external", clustering = c(1, 1, 1, 2, 2, 2)
)
forest <- VegsoupForest(
  x, representation = "presence.absence", num.trees = 1000,
  importance = "permutation", seed = 42
)

importance(forest)
predict(forest)                 # Out-of-bag classes
probability(forest)             # Out-of-bag class probabilities
validate(forest)                # OOB confusion and performance metrics
validate(forest, method = "cv", folds = 3, seed = 42)
as.partition(forest)           # External VegsoupPartition
vegsoup::confusion(x, as.partition(forest))
```

Classes are labelled with the names of partitions. `VegsoupPartition()` takes them
from the sites data, for example names of syntaxa with
`clustering = "association.abbr"`. See `vegsoup::partitionNames()`.

## Penalized regression

`method = "glmnet"` fits a multinomial regression with a ridge penalty instead of a
forest. It can be the better choice for many classes and data from many sources.
All other functions work in the same way:

```r
vegsoup::decostand(x) <- "hellinger"
model <- VegsoupForest(x, method = "glmnet", foldid = block.id)
validate(model)                 # Held-out blocks
probability(model, newdata = new_plots)
```

A cross-validation selects the penalty and provides the stored predictions, there are
no OOB predictions. See `?VegsoupForest` for `alpha`, `lambda` and class weights.

## Vegsoup inheritance

`VegsoupForest` extends the S4 class `Vegsoup`. Its inherited slots contain the
vegetation data used for training, copied from the reference partition.
The ordinary `vegsoup` accessors and matrix conversions work directly:

```r
methods::is(forest, "Vegsoup")  # TRUE
dim(forest)
vegsoup::species(forest)
vegsoup::sites(forest)
vegsoup::taxonomy(forest)
as.matrix(forest, typeof = "numeric")
as.matrix(forest, typeof = "logical")
x <- methods::as(forest, "Vegsoup")
```

Matrix conversion follows the inherited cover scale and `decostand` settings.
For example, `as.matrix(forest)` returns numeric vegetation data even when the
forest was fitted with `representation = "presence.absence"`.

`forest[i, j]` returns a plain `Vegsoup` object containing the selected plots
and species, including when `drop` is supplied. To fit a new forest to a subset,
construct a reference partition for that subset first. `reference(forest)`
continues to return the original `VegsoupPartition`, and `as.partition(forest)`
constructs a partition from the OOB predictions.

Treat the fitted object's vegetation data as a snapshot. Make edits on
`methods::as(forest, "Vegsoup")` or `reference(forest)` and fit a new model.
Forest accessors check that inherited data still match the fitted reference;
they reject objects whose inherited data were changed by a replacement method.

After updating from the earlier class definition, restart R and recreate saved
forest objects using `VegsoupForest()` so that all inherited slots are populated.
The same applies to forests saved with `vegsoup` before version 0.3-0:
`updateVegsoup()` converts vegetation data and partitions, but not a fitted forest.

## Validation

Stored predictions use `ranger`'s **out-of-bag (OOB)** results. A plot's
prediction uses trees for which that plot was excluded from training.
`validate(forest, method = "cv")` instead refits a forest for each held-out fold.
See the [ranger documentation](https://imbs-hl.github.io/ranger/reference/ranger.html)
for backend details.

Results include a confusion matrix, accuracy, mean class recall (balanced
accuracy), Cohen's kappa, a multiclass Brier score and class-wise recall/precision.
All reference classes remain in the table, even when never predicted. Missing
OOB predictions cause an error by default; `missing.action = "omit"` explicitly
excludes them and reports the omissions. More trees may resolve incomplete OOB
coverage. The Brier score here sums squared errors over all classes before
averaging over plots (range 0–2).

Automatic CV is stratified and requires at least `folds` plots in each class.
For predefined or spatial blocks, supply one fold label per plot:

```r
# block.id: your vector of fold labels, optionally named with plot IDs
cv <- validate(forest, method = "cv", foldid = block.id, seed = 42)
cv$per.fold
cv$predictions
```

Every training split must contain all reference classes. If blocks are data sets, some
classes may be known from a single one and cannot be tested. `missing.class = "omit"`
excludes their plots from the metrics and reports them:

```r
cv <- validate(forest, method = "cv", foldid = block.id, missing.class = "omit")
cv$skipped
```

Explicit seeds make
folds and forests reproducible without changing the caller's R random state.

**Interpretation:** the forest tests how well species composition reproduces a
fixed classification. If that classification was obtained by clustering all
plots, OOB/CV do not independently validate the clustering itself. `stable()`
addresses partition stability under resampling, a different question.

Validation uses the fixed matrix returned by `vegsoup`. Data-dependent
transformations such as Wisconsin standardization are not refitted inside
folds; the constructor warns about them. For full-pipeline performance, fit
preprocessing, feature selection and classification using training data only.
Random CV also does not remove spatial dependence; define suitable blocks.

## New plots

```r
predict(forest, newdata = new_plots)
probability(forest, newdata = new_plots)
# Equivalent probability interface:
predict(forest, newdata = new_plots, type = "probability")
```

New data may be a `Vegsoup`, numeric/logical matrix or data frame. Columns match
original species/layer names exactly; column order may differ. Extra species
are ignored. A `Vegsoup` lists occurrences, so training species that are missing
there are absent. In a matrix or data frame they cause an error. Use
`missing.species = "zero"` only when missing columns mean confirmed absences.

The `decostand` setting of the training data applies to a new `Vegsoup`, and
differing cover scales give a warning. Plots without any training species get no
prediction. Numeric matrices must use the training cover scale and transformations;
presence/absence matrices are converted with `value > 0`.

Supplying the training data as `newdata` gives fitted predictions from all trees;
these are not validation results. `as.partition()` converts stored OOB classes
through `clustering`. `vegsoup` numbers represented groups consecutively, so numbers
may differ from the reference if a class is never predicted. The class labels are
kept as names of partitions, and `confusion()` and `accuracy()` of `vegsoup` use them.

## Development checks

The regression suite uses base R, with real `vegsoup` example objects and no
additional test dependencies. Run it through `R CMD check` on the built package.

```sh
R CMD build .
R CMD check --no-manual vegsoupForest_0.2.0.tar.gz
```
