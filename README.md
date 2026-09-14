# VegsoupForest

Random forest extensions for [vegsoup](https://r-forge.r-project.org/projects/vegsoup/).

`VegsoupForest` treats a `VegsoupPartition` as the reference phytosociological
classification and uses species composition to test how predictably separable
the resulting classes are.

## Basic workflow

```r
library(vegsoup)
library(VegsoupForest)

forest <- VegsoupForest(
  vp,
  representation = "presence.absence",
  num.trees = 1000,
  importance = "permutation",
  seed = 42
)

importance(forest)
validate(forest)
probability(forest)
as.partition(forest)
```

`stable()` and `VegsoupForest` answer different questions: stability asks how
reproducible the partition is under resampling, while the forest asks how well
the resulting classes can be predicted from species composition.
