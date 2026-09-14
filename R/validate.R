validate <- function(object, method = c("oob", "cv"), folds = 5,
                     foldid = NULL, seed = NULL,
                     missing.action = c("error", "omit"), ...) {
  .check_object(object)
  .no_dots(...)
  method <- match.arg(method)
  missing.action <- match.arg(missing.action)
  .check_seed(seed)
  response <- factor(vegsoup::partitioning(object@reference), levels = levels(object@predictions))
  if (!is.null(names(response)))
    response <- response[match(rownames(object@predictors), names(response))]
  if (method == "oob") {
    if (!missing(folds) || !is.null(foldid) || !is.null(seed))
      stop("folds, foldid and seed apply only to method = 'cv'", call. = FALSE)
    return(c(list(method = "oob"), .validation_scores(response, object@probabilities, missing.action)))
  }
  if (!is.null(object@ranger.args$inbag))
    stop("CV does not support a custom inbag specification", call. = FALSE)
  .with_seed(seed, {
    ids <- rownames(object@predictors)
    foldid <- .cv_folds(response, folds, foldid, ids)
    fold.levels <- unique(foldid)
    p <- matrix(NA_real_, length(response), nlevels(response), dimnames = list(ids, levels(response)))
    seeds <- stats::setNames(sample.int(.Machine$integer.max, length(fold.levels)), fold.levels)
    per.fold <- vector("list", length(fold.levels))
    for (i in seq_along(fold.levels)) {
      held <- foldid == fold.levels[i]
      args <- object@ranger.args
      args$seed <- unname(seeds[i])
      args$importance <- "none"
      args$local.importance <- FALSE
      args$oob.error <- FALSE
      args$keep.inbag <- FALSE
      if (!is.null(args$case.weights)) args$case.weights <- args$case.weights[!held]
      fit <- .fit_forest(object@predictors[!held, , drop = FALSE], response[!held], args)
      pred <- stats::predict(fit, data = .ranger_data(object@predictors[held, , drop = FALSE]))$predictions
      p[held, ] <- .probability_matrix(pred, levels(response), ids[held])
      score <- .validation_scores(response[held], p[held, , drop = FALSE], "error")
      per.fold[[i]] <- data.frame(fold = fold.levels[i], n = sum(held), accuracy = score$accuracy,
                                 balanced.accuracy = score$balanced.accuracy,
                                 kappa = score$kappa, brier = score$brier)
    }
    c(list(method = "cv", foldid = foldid, seeds = seeds, per.fold = do.call(rbind, per.fold)),
      .validation_scores(response, p, missing.action))
  })
}

.cv_folds <- function(response, folds, foldid, ids) {
  if (is.null(foldid)) {
    if (length(folds) != 1L || !is.numeric(folds) || is.na(folds) || !is.finite(folds) ||
        folds < 2 || folds != floor(folds) || folds > min(table(response)))
      stop("folds must be an integer from 2 to the smallest class size; alternatively supply foldid", call. = FALSE)
    foldid <- integer(length(response))
    for (class in levels(response)) {
      ix <- which(response == class)
      ix <- ix[sample.int(length(ix))]
      foldid[ix] <- rep(seq_len(folds), length.out = length(ix))
    }
  } else {
    if (!is.atomic(foldid) || !is.null(dim(foldid)) || length(foldid) != length(response) || anyNA(foldid))
      stop("foldid must provide one non-missing fold per plot", call. = FALSE)
    if (!is.null(names(foldid))) {
      if (anyDuplicated(names(foldid)) || !setequal(names(foldid), ids))
        stop("Named foldid must match the plot IDs exactly", call. = FALSE)
      foldid <- foldid[match(ids, names(foldid))]
    }
  }
  foldid <- as.character(foldid)
  if (any(!nzchar(foldid)) || length(unique(foldid)) < 2L)
    stop("foldid must contain at least two non-empty folds", call. = FALSE)
  for (fold in unique(foldid)) {
    if (any(table(response[foldid != fold]) == 0))
      stop("Training data for fold ", fold, " omit a reference class", call. = FALSE)
  }
  stats::setNames(foldid, ids)
}

.validation_scores <- function(response, p, missing.action) {
  pred <- .classes(p)
  ok <- !is.na(pred)
  if (any(!ok) && missing.action == "error")
    stop("Missing OOB predictions for ", sum(!ok), " plots. Increase num.trees ",
         "or use missing.action = 'omit' explicitly.", call. = FALSE)
  if (!any(ok)) stop("No complete predictions available for validation", call. = FALSE)
  confusion <- table(reference = response[ok], predicted = pred[ok])
  support <- rowSums(confusion)
  predicted.n <- colSums(confusion)
  correct <- diag(confusion)
  recall <- ifelse(support > 0, correct / support, NA_real_)
  precision <- ifelse(predicted.n > 0, correct / predicted.n, NA_real_)
  accuracy <- sum(correct) / sum(confusion)
  expected <- sum(support * predicted.n) / sum(confusion)^2
  truth <- outer(as.character(response[ok]), colnames(p), "==") * 1
  list(confusion = confusion, accuracy = accuracy,
       balanced.accuracy = mean(recall, na.rm = TRUE),
       kappa = if (expected < 1) (accuracy - expected) / (1 - expected) else NA_real_,
       brier = mean(rowSums((p[ok, , drop = FALSE] - truth)^2)),
       by.class = data.frame(class = levels(response), support = unname(support),
                             recall = unname(recall), precision = unname(precision)),
       n = sum(ok), n.omitted = sum(!ok), omitted = which(!ok), predictions = pred, probabilities = p)
}
