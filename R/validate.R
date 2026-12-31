validate <- function(object, method = c("oob", "cv"), folds = 5,
                     foldid = NULL, seed = NULL,
                     missing.action = c("error", "omit"),
                     missing.class = c("error", "omit"), ...) {
  .check_object(object)
  .no_dots(...)
  glmnet <- object@method == "glmnet"
  # Stored predictions of glmnet are those of the cross-validation in the constructor.
  stored <- glmnet && missing(method) && missing(folds) && is.null(foldid) && is.null(seed)
  method <- if (glmnet && missing(method)) "cv" else match.arg(method)
  if (glmnet && method == "oob")
    stop("There are no OOB predictions for method = 'glmnet', use method = 'cv'", call. = FALSE)
  missing.action <- match.arg(missing.action)
  missing.class <- match.arg(missing.class)
  .check_seed(seed)
  response <- .reference_classes(object@reference)
  if (!is.null(names(response)))
    response <- response[match(rownames(object@predictors), names(response))]
  if (method == "oob") {
    if (!missing(folds) || !is.null(foldid) || !is.null(seed))
      stop("folds, foldid and seed apply only to method = 'cv'", call. = FALSE)
    return(c(list(method = "oob"), .validation_scores(response, object@probabilities, missing.action)))
  }
  if (!is.null(object@ranger.args$inbag))
    stop("CV does not support a custom inbag specification", call. = FALSE)
  least <- .least(object@method)
  if (stored) {
    foldid <- object@foldid
    skipped <- .skipped(response, foldid, least, missing.class)
    return(c(list(method = "cv", foldid = foldid, seeds = NULL,
                  per.fold = .per_fold(response, object@probabilities, foldid, skipped$plots),
                  skipped = skipped$classes),
      .validation_scores(response, object@probabilities, missing.action, skipped$plots)))
  }
  .with_seed(seed, {
    ids <- rownames(object@predictors)
    foldid <- .cv_folds(response, folds, foldid, ids)
    skipped <- .skipped(response, foldid, least, missing.class)
    fold.levels <- unique(foldid)
    p <- matrix(NA_real_, length(response), nlevels(response), dimnames = list(ids, levels(response)))
    seeds <- stats::setNames(sample.int(.Machine$integer.max, length(fold.levels)), fold.levels)
    for (i in seq_along(fold.levels)) {
      held <- foldid == fold.levels[i]
      p[held, ] <- if (glmnet) {
        fit <- .fit_glmnet(object@predictors[!held, , drop = FALSE], response[!held], object@glmnet.args)
        .predict_glmnet(fit, object@predictors[held, , drop = FALSE],
                        utils::tail(object@glmnet.args$lambda, 1), levels(response))
      } else {
        .fold_forest(object, response, held, unname(seeds[i]))
      }
    }
    c(list(method = "cv", foldid = foldid, seeds = seeds,
           per.fold = .per_fold(response, p, foldid, skipped$plots),
           skipped = skipped$classes),
      .validation_scores(response, p, missing.action, skipped$plots))
  })
}

# Probabilities of held-out plots, classes that are missing in the training data get zero.
.fold_forest <- function(object, response, held, seed) {
  args <- object@ranger.args
  args$seed <- seed
  args$importance <- "none"
  args$local.importance <- FALSE
  args$oob.error <- FALSE
  args$keep.inbag <- FALSE
  if (!is.null(args$case.weights)) args$case.weights <- args$case.weights[!held]
  y <- droplevels(response[!held])
  if (nlevels(y) < 2L)
    stop("The training data of a fold must contain at least two classes", call. = FALSE)
  if (!is.null(args$class.weights))
    args$class.weights <- args$class.weights[levels(response) %in% levels(y)]
  fit <- .fit_forest(object@predictors[!held, , drop = FALSE], y, args)
  p <- stats::predict(fit, data = .ranger_data(object@predictors[held, , drop = FALSE]))$predictions
  # ranger returns a vector for a single plot
  if (is.null(dim(p))) p <- matrix(p, nrow = 1L, dimnames = list(NULL, names(p)))
  .fill_classes(.probability_matrix(p, levels(y), rownames(object@predictors)[held]), levels(response))
}

.fill_classes <- function(p, classes) {
  out <- matrix(0, nrow(p), length(classes), dimnames = list(rownames(p), classes))
  out[, colnames(p)] <- p
  out
}

# Fewest training plots of a class: glmnet cannot use classes of a single plot.
.least <- function(method) if (method == "glmnet") 2L else 1L

# Held-out plots can only be recognized if the other folds contain their class.
.skipped <- function(response, foldid, least, missing.class) {
  n <- table(factor(foldid, levels = unique(foldid)), response)
  training <- matrix(colSums(n), nrow(n), ncol(n), byrow = TRUE) - n
  plots <- training[cbind(match(foldid, rownames(n)), as.integer(response))] < least
  classes <- data.frame(class = character(), n = integer(), folds = character())
  if (any(plots)) {
    if (missing.class == "error") {
      i <- which(plots)[1L]
      stop("Training data for fold ", foldid[i], " omit a reference class",
           if (least > 1L) " or have a single plot of it", ": ", as.character(response[i]),
           ". Use missing.class = 'omit' to skip and report such plots.", call. = FALSE)
    }
    label <- droplevels(response[plots])
    classes <- data.frame(class = levels(label), n = as.vector(table(label)),
      folds = as.vector(tapply(foldid[plots], label, function(f) paste(unique(f), collapse = ", "))),
      stringsAsFactors = FALSE)
    message("Skipped ", sum(plots), " plots of ", nrow(classes),
            " classes that are missing in the training data of their fold: ",
            paste(classes$class, collapse = ", "))
  }
  list(plots = plots, classes = classes)
}

.per_fold <- function(response, p, foldid, skipped) {
  do.call(rbind, lapply(unique(foldid), function(fold) {
    held <- foldid == fold
    use <- held & !skipped
    if (!any(use))
      return(data.frame(fold = fold, n = 0L, accuracy = NA_real_, balanced.accuracy = NA_real_,
                        kappa = NA_real_, brier = NA_real_))
    score <- .validation_scores(response[use], p[use, , drop = FALSE], "error")
    data.frame(fold = fold, n = sum(use), accuracy = score$accuracy,
               balanced.accuracy = score$balanced.accuracy,
               kappa = score$kappa, brier = score$brier)
  }))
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
  stats::setNames(foldid, ids)
}

.validation_scores <- function(response, p, missing.action, skipped = logical(length(response))) {
  pred <- .classes(p)
  missing <- is.na(pred) & !skipped
  ok <- !missing & !skipped
  if (any(missing) && missing.action == "error")
    stop("Missing OOB predictions for ", sum(missing), " plots. Increase num.trees ",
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
       n = sum(ok), n.omitted = sum(missing), omitted = which(missing),
       n.skipped = sum(skipped), predictions = pred, probabilities = p)
}
