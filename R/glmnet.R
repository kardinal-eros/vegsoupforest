# Penalized multinomial regression as an alternative to random forests.
.glmnet_defaults <- list(alpha = 0, lambda = NULL, nlambda = 20, class.weights = "balanced",
                         standardize = FALSE, folds = NULL, foldid = NULL)

.glmnet_args <- function(dots) {
  nms <- names(dots)
  if (length(dots) && (is.null(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms)))
    stop("Arguments in ... must have unique, non-empty names", call. = FALSE)
  if (any(!nms %in% names(.glmnet_defaults)))
    stop("Unknown arguments for method = 'glmnet': ",
         paste(setdiff(nms, names(.glmnet_defaults)), collapse = ", "), call. = FALSE)
  args <- .glmnet_defaults
  args[nms] <- dots
  number <- function(x) is.numeric(x) && length(x) > 0L && all(is.finite(x))
  if (!number(args$alpha) || length(args$alpha) != 1L || args$alpha < 0 || args$alpha > 1)
    stop("alpha must be a number from 0 to 1", call. = FALSE)
  if (!is.null(args$lambda) && (!number(args$lambda) || any(args$lambda <= 0)))
    stop("lambda must be NULL or positive numbers", call. = FALSE)
  if (!number(args$nlambda) || length(args$nlambda) != 1L || args$nlambda < 2)
    stop("nlambda must be a number of at least 2", call. = FALSE)
  if (!isTRUE(args$standardize) && !isFALSE(args$standardize))
    stop("standardize must be TRUE or FALSE", call. = FALSE)
  args$class.weights <- match.arg(args$class.weights, c("balanced", "equal"))
  args
}

# Fit the whole path of penalties. Classes with a single plot cannot be used.
.fit_glmnet <- function(x, y, args) {
  n <- table(y)
  use <- y %in% names(n)[n >= 2L]
  y <- droplevels(y[use])
  if (nlevels(y) < 2L)
    stop("The training data must contain at least two classes with two or more plots", call. = FALSE)
  weights <- rep(1, length(y))
  if (args$class.weights == "balanced") weights <- as.vector(1 / table(y)[y])
  control <- list(x = Matrix::Matrix(unname(x[use, , drop = FALSE]), sparse = TRUE), y = y,
                  family = "multinomial", weights = weights / mean(weights),
                  alpha = args$alpha, standardize = args$standardize)
  if (is.null(args$lambda)) {
    control$nlambda <- args$nlambda
    # The path starts at a 1000 times larger penalty for ridge regression.
    control$lambda.min.ratio <- if (args$alpha < 0.001) 1e-7 else 1e-4
  } else {
    control$lambda <- args$lambda
  }
  # Small classes are common in vegetation tables, glmnet warns for each of them.
  withCallingHandlers(do.call(glmnet::glmnet, control), warning = function(w) {
    if (grepl("dangerous ground", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
}

# Array of probabilities for plots, classes and penalties
.path_glmnet <- function(model, x, lambda, classes) {
  p <- stats::predict(model, newx = Matrix::Matrix(unname(x), sparse = TRUE), s = lambda,
                      type = "response")
  out <- array(0, c(nrow(x), length(classes), length(lambda)),
               dimnames = list(rownames(x), classes, NULL))
  out[, model$classnames, ] <- p
  out
}

.predict_glmnet <- function(model, x, lambda, classes) {
  p <- .path_glmnet(model, x, lambda, classes)
  matrix(p, nrow(x), length(classes), dimnames = list(rownames(x), classes))
}

.glmnet_object <- function(x, response, dots, importance, seed) {
  args <- .glmnet_args(dots)
  if (ncol(x) < 2L) stop("method = 'glmnet' needs at least two species", call. = FALSE)
  if (is.null(args$folds)) args$folds <- max(2L, min(5L, table(response)))
  foldid <- .with_seed(seed, .cv_folds(response, args$folds, args$foldid, rownames(x)))
  args$folds <- args$foldid <- NULL
  if (length(args$lambda) == 1L) {
    # Results for a single penalty are more reliable at the end of a path.
    lambda <- args$lambda * 10^seq(3, 0, length.out = 10)
  } else {
    lambda <- sort(unique(args$lambda), decreasing = TRUE)
    if (is.null(args$lambda)) lambda <- .fit_glmnet(x, response, args)$lambda
  }
  choose <- length(args$lambda) != 1L
  args$lambda <- lambda
  untrained <- suppressMessages(.skipped(response, foldid, .least("glmnet"), "omit"))
  if (nrow(untrained$classes))
    warning("Cross-validation cannot recognize classes that are missing in the training data ",
            "of a fold: ", paste(untrained$classes$class, collapse = ", "),
            ". validate() requires missing.class = 'omit'.", call. = FALSE)
  if (all(untrained$plots))
    stop("No class is represented in the training data of all folds", call. = FALSE)

  # Held-out probabilities for all penalties, the best has the lowest deviance.
  p <- array(0, c(nrow(x), nlevels(response), length(lambda)))
  for (fold in unique(foldid)) {
    held <- foldid == fold
    model <- .fit_glmnet(x[!held, , drop = FALSE], response[!held], args)
    p[held, , ] <- .path_glmnet(model, x[held, , drop = FALSE], lambda, levels(response))
  }
  use <- which(!untrained$plots)
  deviance <- vapply(seq_along(lambda), function(i)
    -2 * mean(log(pmax(p[cbind(use, as.integer(response)[use], i)], 1e-10))), numeric(1))
  best <- if (choose) which.min(deviance) else length(lambda)
  args$lambda <- lambda[seq_len(best)]
  model <- .fit_glmnet(x, response, args)
  p <- matrix(p[, , best], nrow(x), nlevels(response), dimnames = list(rownames(x), levels(response)))

  imp <- data.frame(species = character(), importance = numeric())
  if (!identical(importance, "none")) {
    b <- vapply(stats::coef(model, s = lambda[best]), function(b) as.vector(b)[-1L], numeric(ncol(x)))
    b <- rowMeans(abs(b - rowMeans(b))) * apply(x, 2, stats::sd)
    imp <- data.frame(species = colnames(x), importance = b, stringsAsFactors = FALSE)
    imp <- imp[order(imp$importance, decreasing = TRUE), , drop = FALSE]
    rownames(imp) <- NULL
  }
  args$deviance <- data.frame(lambda = lambda, deviance = deviance)
  list(model = model, probabilities = p, importance = imp, args = args, foldid = foldid)
}
