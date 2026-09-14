# vegsoupForest 0.1.0

- Use stored OOB predictions for validation, replacing training-set predictions.
- Add stratified CV, predefined folds, reproducible seeds and class-wise metrics.
- Register the ordinary `predict()` method without masking `stats::predict`.
- Import the required `vegsoup` S4 class and use current `typeof`, `clustering`
  and plot-ID interfaces; keep reference labels fixed in validation.
- Match species names exactly and handle incomplete OOB coverage explicitly.
- Add package documentation and regression tests using real vegetation objects.
