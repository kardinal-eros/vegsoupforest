# See man/VegsoupForest.Rd for the public interface.
setClass("VegsoupForest", contains = "Vegsoup",
  slots = c(
    model = "ANY", reference = "VegsoupPartition", predictions = "factor",
    probabilities = "matrix", importance = "data.frame", call = "call",
    representation = "character", predictors = "matrix", ranger.args = "list",
    method = "character", glmnet.args = "list", foldid = "character"
  ),
  validity = function(object) {
    if (!base::identical(methods::as(object, "Vegsoup"),
                         methods::as(object@reference, "Vegsoup")))
      return(paste("Inherited Vegsoup data differ from the fitted reference.",
                   "Modify a separate Vegsoup or VegsoupPartition and refit the forest."))
    TRUE
  }
)

VegsoupForest <- function(x, representation = c("numeric", "presence.absence"),
                         num.trees = 500, mtry = NULL, min.node.size = 1,
                         importance = "permutation", seed = NULL,
                         method = c("ranger", "glmnet"), ...) {
  if (!methods::is(x, "VegsoupPartition"))
    stop("x must be a VegsoupPartition", call. = FALSE)
  representation <- match.arg(representation)
  method <- match.arg(method)
  if (method == "glmnet" && !(missing(num.trees) && missing(mtry) && missing(min.node.size)))
    stop("num.trees, mtry and min.node.size apply only to method = 'ranger'", call. = FALSE)
  .check_seed(seed)
  predictors <- .species_matrix(x, representation)
  response <- .reference_classes(x)
  if (length(response) != nrow(predictors) || anyNA(response))
    stop("The reference must provide one non-missing class per plot", call. = FALSE)
  if (!is.null(names(response))) {
    if (anyDuplicated(names(response)) || !setequal(names(response), rownames(predictors)))
      stop("Reference class names must match the plot IDs", call. = FALSE)
    response <- response[match(rownames(predictors), names(response))]
  }
  if (nlevels(response) < 2L)
    stop("The reference must contain at least two classes", call. = FALSE)
  if (representation == "numeric") {
    transformations <- vegsoup::decostand(x)
    if (.data_dependent(transformations))
      warning("The numeric representation uses a potentially data-dependent ",
              "transformation. OOB/CV evaluate the fixed transformed matrix; ",
              "they do not refit preprocessing within training samples.", call. = FALSE)
  }
  dots <- list(...)
  if (method == "glmnet") {
    fit <- .glmnet_object(predictors, response, dots, importance, seed)
    return(new("VegsoupForest", methods::as(x, "Vegsoup"),
        model = fit$model, reference = x, predictions = .classes(fit$probabilities),
        probabilities = fit$probabilities, importance = fit$importance, call = match.call(),
        representation = representation, predictors = predictors, ranger.args = list(),
        method = method, glmnet.args = fit$args, foldid = fit$foldid))
  }
  .check_ranger_args(dots)
  args <- c(list(num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
                 importance = importance, seed = seed, probability = TRUE,
                 write.forest = TRUE, oob.error = TRUE), dots)
  model <- .with_seed(seed, .fit_forest(predictors, response, args))
  probabilities <- .probability_matrix(model$predictions, levels(response), rownames(predictors))
  predicted <- .classes(probabilities)
  if (anyNA(predicted))
    warning("Some plots have no OOB prediction; increase num.trees or adjust sampling. ",
            "validate() requires complete predictions by default.", call. = FALSE)
  values <- model$variable.importance
  imp <- data.frame(species = character(), importance = numeric())
  if (length(values)) {
    imp <- data.frame(
      species = colnames(predictors)[match(names(values), .feature_ids(predictors))],
      importance = unname(values), stringsAsFactors = FALSE)
    imp <- imp[order(imp$importance, decreasing = TRUE), , drop = FALSE]
    rownames(imp) <- NULL
  }
  new("VegsoupForest", methods::as(x, "Vegsoup"),
      model = model, reference = x, predictions = predicted,
      probabilities = probabilities, importance = imp, call = match.call(),
      representation = representation, predictors = predictors, ranger.args = args,
      method = method, glmnet.args = list(), foldid = character())
}

setMethod("show", "VegsoupForest", function(object) {
  .check_object(object)
  cat("VegsoupForest\n")
  cat("  plots:", nrow(object@predictors), "\n")
  cat("  classes:", nlevels(object@predictions), "\n")
  cat("  predictors:", ncol(object@predictors), "\n")
  cat("  representation:", object@representation, "\n")
  if (object@method == "glmnet") {
    cat("  method: penalized multinomial regression (glmnet)\n")
    cat("  alpha:", object@glmnet.args$alpha, "\n")
    cat("  lambda:", signif(utils::tail(object@glmnet.args$lambda, 1), 3), "\n")
    cat("  stored predictions: cross-validation,", length(unique(object@foldid)), "folds\n")
  } else {
    cat("  trees:", object@model$num.trees, "\n")
    cat("  stored predictions: out-of-bag (OOB)\n")
  }
})
