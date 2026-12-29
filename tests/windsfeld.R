library(vegsoup)
library(vegsoupForest)

# Integration test using the recorded syntaxa, rather than artificial classes.
# Run with source("tests/windsfeld.R") or Rscript tests/windsfeld.R.
data(windsfeld, package = "vegsoup")
# Label "unc smp" marks plots that are not assigned to a syntaxon.
has.reference <- windsfeld$association.abbr != "unc smp"
x <- windsfeld[has.reference, ]
p <- VegsoupPartition(x, clustering = "association.abbr")

# Partitions are named after the syntaxa, these are the class labels.
classes <- function(p) factor(partitionNames(p)[partitioning(p)], levels = partitionNames(p))
response <- classes(p)
plot.ids <- rownames(p)
class.sizes <- table(response)
class.key <- unique(data.frame(
  class = as.character(response),
  syntaxon = as.character(x$association.abbr),
  stringsAsFactors = FALSE
))
class.key <- class.key[match(levels(response), class.key$class), ]
class.key$n <- as.integer(class.sizes[class.key$class])
rownames(class.key) <- NULL

stopifnot(
  nrow(x) == sum(has.reference),
  !anyNA(x$association.abbr),
  !anyNA(response),
  nrow(class.key) == getK(p),
  !anyDuplicated(class.key$class),
  !anyDuplicated(class.key$syntaxon),
  identical(class.key$class, class.key$syntaxon),
  sum(class.key$n) == nrow(p)
)

# OOB evaluation retains every labelled plot, including singleton syntaxa.
forest <- VegsoupForest(
  p, representation = "numeric", num.trees = 500,
  importance = "permutation", seed = 42, num.threads = 1
)
oob <- validate(forest)
oob.probability <- probability(forest)
oob.classes <- predict(forest)
stopifnot(
  methods::validObject(forest),
  methods::is(forest, "Vegsoup"),
  identical(dim(forest), dim(p)),
  identical(vegsoup::sites(forest), vegsoup::sites(p)),
  identical(forest$association.abbr, x$association.abbr),
  isTRUE(all.equal(as.matrix(forest), as.matrix(p))),
  identical(reference(forest), p),
  identical(names(oob.classes), plot.ids),
  identical(rownames(oob.probability), plot.ids),
  identical(colnames(oob.probability), levels(response)),
  all(dim(oob.probability) == c(nrow(p), getK(p))),
  all(is.finite(oob.probability)),
  all(oob.probability >= 0 & oob.probability <= 1),
  all(abs(rowSums(oob.probability) - 1) < 1e-10),
  identical(oob$predictions, oob.classes),
  oob$n == nrow(p), oob$n.omitted == 0L,
  sum(oob$confusion) == nrow(p),
  all(dim(oob$confusion) == c(getK(p), getK(p))),
  isTRUE(all.equal(oob$accuracy, mean(oob.classes == response)))
)

# A singleton's true class cannot occur in the trees used for its OOB result.
singleton <- class.sizes[as.character(response)] == 1L
if (any(singleton)) {
  singleton.probability <- oob.probability[cbind(
    which(singleton), match(as.character(response[singleton]), colnames(oob.probability))
  )]
  stopifnot(all(singleton.probability == 0))

  # CV on the full reference must reject an impossible training split.
  cv.error <- tryCatch(
    validate(forest, method = "cv", folds = 2, seed = 42),
    error = identity
  )
  stopifnot(
    inherits(cv.error, "error"),
    grepl("smallest class size", conditionMessage(cv.error), fixed = TRUE)
  )
}

prediction.table <- data.frame(
  plot = plot.ids,
  reference = class.key$syntaxon[match(as.character(response), class.key$class)],
  predicted = class.key$syntaxon[match(as.character(oob.classes), class.key$class)],
  probability = apply(oob.probability, 1, max),
  correct = as.character(oob.classes) == as.character(response),
  row.names = NULL
)
species.importance <- importance(forest)
stopifnot(
  !anyNA(prediction.table),
  setequal(species.importance$species, colnames(as.matrix(p))),
  !anyDuplicated(species.importance$species)
)

# Conversion may renumber classes; test group membership, not integer labels.
predicted.partition <- as.partition(forest)
converted <- as.character(partitioning(predicted.partition))
stopifnot(
  methods::is(predicted.partition, "VegsoupPartition"),
  identical(rownames(predicted.partition), plot.ids),
  identical(outer(converted, converted, "=="),
            outer(as.character(oob.classes), as.character(oob.classes), "=="))
)

# Separate CV example: only syntaxa represented by at least two plots.
# These scores describe a smaller dataset and are not directly comparable
# to the full-data OOB score above. No syntaxa are merged.
cv.excluded <- class.key[class.key$n < 2L, , drop = FALSE]
cv.x <- x[!singleton, ]
cv.p <- VegsoupPartition(cv.x, clustering = "association.abbr")
cv.response <- classes(cv.p)
cv.folds <- min(5L, min(table(cv.response)))
stopifnot(nrow(cv.x) == nrow(x) - sum(singleton), cv.folds >= 2L)
cv.forest <- VegsoupForest(
  cv.p, representation = "numeric", num.trees = 500,
  importance = "none", seed = 42, num.threads = 1
)
cv <- validate(cv.forest, method = "cv", folds = cv.folds, seed = 42)
stopifnot(
  cv$n == nrow(cv.p), cv$n.omitted == 0L,
  identical(names(cv$foldid), rownames(cv.p)),
  identical(names(cv$predictions), rownames(cv.p)),
  identical(colnames(cv$probabilities), levels(cv.response)),
  all(is.finite(cv$probabilities)),
  all(abs(rowSums(cv$probabilities) - 1) < 1e-10),
  sum(cv$confusion) == nrow(cv.p),
  sum(cv$per.fold$n) == nrow(cv.p),
  nrow(cv$per.fold) == cv.folds,
  all(table(cv$foldid, cv.response) > 0L),
  isTRUE(all.equal(cv$accuracy, mean(cv$predictions == cv.response)))
)

# Predict plots without a reference syntaxon. They are not validation data.
# Subsetting this same survey drops absent species columns, so filling those
# with zeros is justified here. Compare against the original complete matrix.
unclassified <- windsfeld[!has.reference, ]
new.probability <- probability(forest, unclassified, missing.species = "zero")
stopifnot(identical(new.probability, probability(forest, unclassified)))
complete.matrix <- as.matrix(windsfeld, typeof = "numeric")
expected.probability <- probability(
  forest, complete.matrix[!has.reference, colnames(as.matrix(p)), drop = FALSE]
)
new.classes <- predict(forest, unclassified, missing.species = "zero")
stopifnot(
  nrow(new.probability) == sum(!has.reference),
  identical(rownames(new.probability), rownames(unclassified)),
  isTRUE(all.equal(new.probability, expected.probability)),
  all(abs(rowSums(new.probability) - 1) < 1e-10),
  !anyNA(new.classes)
)
unclassified.predictions <- data.frame(
  plot = rownames(unclassified),
  predicted = class.key$syntaxon[match(as.character(new.classes), class.key$class)],
  probability = apply(new.probability, 1, max),
  row.names = NULL
)

# Inspect these objects after source(): class.key, prediction.table, oob, cv,
# cv.excluded, species.importance and unclassified.predictions.
performance <- data.frame(
  evaluation = c("OOB: all labelled plots", "CV: syntaxa with >= 2 plots"),
  plots = c(oob$n, cv$n),
  classes = c(getK(p), getK(cv.p)),
  accuracy = c(oob$accuracy, cv$accuracy),
  balanced.accuracy = c(oob$balanced.accuracy, cv$balanced.accuracy),
  kappa = c(oob$kappa, cv$kappa),
  brier = c(oob$brier, cv$brier)
)
cat("\nWindsfeld: recorded syntaxa\n")
print(class.key, row.names = FALSE)
cat("\nValidation of fixed reference classes (no minimum accuracy asserted):\n")
print(performance, row.names = FALSE, digits = 3)
cat("\nCV excludes", nrow(cv.excluded), "singleton syntaxa /", sum(singleton), "plots.\n")
cat("\nMost important species:\n")
print(head(species.importance, 10), row.names = FALSE)
cat("\nPredictions for unclassified plots (not validated):\n")
print(unclassified.predictions, row.names = FALSE, digits = 3)
cat("\nWindsfeld integration test passed.\n")
