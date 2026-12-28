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
