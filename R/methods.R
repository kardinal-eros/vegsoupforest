.subset_forest <- function(x, i, j, ..., drop = TRUE) {
  # A changed data set cannot retain the full training set's fitted results.
  data <- methods::as(x, "Vegsoup")
  if (missing(i) && missing(j)) return(data[, , ...])
  if (missing(i)) return(data[, j, ...])
  if (missing(j)) return(data[i, , ...])
  data[i, j, ...]
}

setMethod("[", signature(x = "VegsoupForest", i = "ANY", j = "ANY", drop = "ANY"),
          .subset_forest)
# vegsoup defines its method for drop = "missing". Without a method for the same
# signature, x[i, j] dispatches to the inherited one and keeps the forest class.
setMethod("[", signature(x = "VegsoupForest", i = "ANY", j = "ANY", drop = "missing"),
          .subset_forest)

predict.VegsoupForest <- function(object, newdata = NULL,
                                 type = c("class", "probability"),
                                 missing.species = c("error", "zero"), ...) {
  .check_object(object)
  type <- match.arg(type)
  p <- probability(object, newdata = newdata, missing.species = missing.species, ...)
  if (type == "probability") p else .classes(p)
}

probability <- function(object, newdata = NULL,
                        missing.species = c("error", "zero"), ...) {
  .check_object(object)
  missing.species <- match.arg(missing.species)
  if (is.null(newdata)) {
    .no_dots(...)
    return(object@probabilities)
  }
  x <- .species_matrix(newdata, object@representation)
  required <- colnames(object@predictors)
  missing <- setdiff(required, colnames(x))
  if (length(missing) && missing.species == "error")
    stop("Missing training species: ", paste(missing, collapse = ", "),
         ". Use missing.species = 'zero' only for confirmed absences.", call. = FALSE)
  if (length(missing))
    x <- cbind(x, matrix(0, nrow(x), length(missing), dimnames = list(rownames(x), missing)))
  x <- x[, required, drop = FALSE]
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(!names(dots) %in%
      c("num.threads", "verbose")) || anyDuplicated(names(dots))))
    stop("Prediction arguments in ... must be num.threads or verbose", call. = FALSE)
  p <- do.call(stats::predict, c(list(object = object@model, data = .ranger_data(x)), dots))$predictions
  .probability_matrix(p, levels(object@predictions), rownames(x))
}

importance <- function(object, ...) {
  .check_object(object)
  .no_dots(...)
  object@importance
}

forest.model <- function(object) {
  .check_object(object)
  object@model
}

reference <- function(object) {
  .check_object(object)
  object@reference
}

predictions <- function(object) {
  .check_object(object)
  object@predictions
}

as.partition <- function(object, ...) {
  .check_object(object)
  .no_dots(...)
  if (anyNA(object@predictions))
    stop("Cannot form a partition with missing OOB predictions", call. = FALSE)
  vegsoup::VegsoupPartition(object@reference, method = "external",
                            clustering = as.integer(object@predictions))
}

diagnostic <- function(object, ...) {
  .check_object(object)
  list(reference = object@reference, predictions = object@predictions,
       probabilities = object@probabilities, importance = object@importance,
       validation = validate(object, ...))
}
