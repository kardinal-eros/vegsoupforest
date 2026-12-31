# vegsoupForest 0.2.0

- `VegsoupForest(method = "glmnet")` fits a penalized multinomial regression with
  package `glmnet` as an alternative to random forests. Stored predictions are
  those of a cross-validation, which also selects the penalty. Whole data sets or
  other blocks can be held out with `foldid`.
- `validate(missing.class = "omit")` skips plots of classes that are missing in the
  training data of a fold, e.g. syntaxa of a single data set, and reports them as
  `skipped`. The default is still an error.
- Fitted objects have additional slots and must be created again.

# vegsoupForest 0.1.3

- Use the names of partitions as class labels, e.g. names of syntaxa, in
  predictions, probabilities and validation results. Partitions without names
  keep their numbers. Requires `vegsoup` 0.3-24 or later.
- `as.partition()` keeps the class labels as names of partitions. The result can be
  compared with `vegsoup::confusion(reference(forest), as.partition(forest))` and
  `accuracy()`, also if some classes are never predicted.
- Treat training species that are not listed in a new `Vegsoup` object as absent.
  Matrices and data frames still need all training species by default.
- Apply `decostand` of the training data to new `Vegsoup` objects, and warn if cover
  scales differ or if the transformation depends on the whole data set.
- Give no prediction for new plots without any training species.

# vegsoupForest 0.1.2

- Require `vegsoup` 0.3-7 or later. Forests saved with `vegsoup` before
  version 0.3-0 must be fitted again.
- Return plain `Vegsoup` data from `forest[i, j]` without argument `drop`. The
  method inherited from `Vegsoup` was used instead and returned an invalid forest.
- Use variable `association.abbr` of the revised `windsfeld` data in the tests,
  and treat plots labelled "unc smp" as unclassified.

# vegsoupForest 0.1.1

- Extend `Vegsoup` and initialize inherited vegetation data from the reference
  partition. Standard species, site, taxonomy and matrix accessors now apply.
- Return plain `Vegsoup` data from forest subsetting and detect inherited-data
  changes before returning fitted results. Recreate objects from older class definitions.
- Use stored OOB predictions for validation, replacing training-set predictions.
- Add stratified CV, predefined folds, reproducible seeds and class-wise metrics.
- Register the ordinary `predict()` method without masking `stats::predict`.
- Import the required `vegsoup` S4 class and use current `typeof`, `clustering`
  and plot-ID interfaces; keep reference labels fixed in validation.
- Match species names exactly and handle incomplete OOB coverage explicitly.
- Add package documentation and regression tests using real vegetation objects.
