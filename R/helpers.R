.check_object <- function(object) {
  if (!methods::is(object, "VegsoupForest"))
    stop("object must be a VegsoupForest", call. = FALSE)
  methods::validObject(object)
}

.no_dots <- function(...) {
  if (length(list(...))) stop("Unused arguments in ...", call. = FALSE)
}

.check_seed <- function(seed) {
  if (!is.null(seed) && (length(seed) != 1L || !is.numeric(seed) || is.na(seed) ||
      !is.finite(seed) || seed < 1 || seed > .Machine$integer.max || seed != floor(seed)))
    stop("seed must be NULL or a positive integer", call. = FALSE)
}

# A supplied seed must not alter the caller's random-number stream.
.with_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (existed) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  force(code)
}

.species_matrix <- function(x, representation) {
  if (methods::is(x, "Vegsoup")) {
    x <- as.matrix(x, typeof = if (representation == "numeric") "numeric" else "logical")
  } else if (!is.matrix(x) && !is.data.frame(x)) {
    stop("newdata must be a Vegsoup, matrix or data.frame", call. = FALSE)
  }
  if (is.data.frame(x) && !all(vapply(x, function(z)
      is.numeric(z) || is.logical(z), logical(1))))
    stop("Species columns must be numeric or logical", call. = FALSE)
  x <- as.matrix(x)
  if (!is.numeric(x) && !is.logical(x))
    stop("Species columns must be numeric or logical", call. = FALSE)
  if (!nrow(x) || !ncol(x))
    stop("The species matrix must have plots and species", call. = FALSE)
  if (is.null(colnames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(colnames(x))) || anyDuplicated(colnames(x)))
    stop("Species names must be present, non-empty and unique", call. = FALSE)
  if (any(!is.finite(x)))
    stop("Species values must be finite and non-missing", call. = FALSE)
  if (representation == "presence.absence") {
    if (any(x < 0)) stop("Presence/absence values must be non-negative", call. = FALSE)
    x <- x > 0
  }
  storage.mode(x) <- "double"
  x
}

# Reference classes in the order of partition numbers, labelled with the names of
# partitions. Partitions without names use their numbers.
.reference_classes <- function(x) {
  part <- vegsoup::partitioning(x)
  out <- factor(part, levels = sort(unique(part)), labels = vegsoup::partitionNames(x))
  names(out) <- names(part)
  out
}

# Transformations other than these use more than a single plot.
.data_dependent <- function(transformations) {
  any(!transformations %in% c("total", "normalize", "hellinger", "pa", "cap", "rank", "rrank"))
}

# Prepare new plots given as Vegsoup in the same way as the training data.
.new_vegsoup <- function(object, newdata) {
  newdata <- methods::as(newdata, "Vegsoup")
  if (object@representation != "numeric") return(newdata)
  training <- methods::as(object, "Vegsoup")
  transformations <- vegsoup::decostand(training)
  if (vegsoup::coverscale(training)@name != vegsoup::coverscale(newdata)@name &&
      !any(transformations == "pa"))
    warning("Cover scales of newdata (", vegsoup::coverscale(newdata)@name,
            ") and training data (", vegsoup::coverscale(training)@name,
            ") are not the same", call. = FALSE)
  if (!identical(transformations, vegsoup::decostand(newdata))) {
    message("Use decostand of the training data for newdata: ",
            if (is.null(transformations)) "none" else paste(transformations, collapse = ", "))
    vegsoup::decostand(newdata) <- transformations
  }
  if (.data_dependent(transformations))
    warning("decostand of the training data depends on the whole data set; ",
            "results change with the plots in newdata", call. = FALSE)
  # Cumulative abundance profiles must cover all layers of the training data.
  if (any(transformations == "cap"))
    newdata@layers <- union(vegsoup::layers(training), vegsoup::layers(newdata))
  newdata
}

.feature_ids <- function(x) paste0("species", seq_len(ncol(x)))

.ranger_data <- function(x) {
  x <- as.data.frame(x, check.names = FALSE)
  names(x) <- .feature_ids(x)
  x
}

.check_ranger_args <- function(dots) {
  if (!length(dots)) return(invisible(NULL))
  nms <- names(dots)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms))
    stop("Arguments in ... must have unique, non-empty names", call. = FALSE)
  reserved <- c("formula", "data", "x", "y", "probability", "write.forest",
                "oob.error", "dependent.variable.name", "status.variable.name",
                "classification", "holdout", "na.action", "quantreg")
  if (any(nms %in% reserved))
    stop("These ranger arguments are managed by VegsoupForest: ",
         paste(intersect(nms, reserved), collapse = ", "), call. = FALSE)
  if (any(!nms %in% names(formals(ranger::ranger))))
    stop("Unknown ranger arguments: ",
         paste(setdiff(nms, names(formals(ranger::ranger))), collapse = ", "), call. = FALSE)
  if (any(nms %in% c("always.split.variables", "split.select.weights")))
    stop("Variable-selection arguments are not supported yet", call. = FALSE)
}

.fit_forest <- function(x, y, args) {
  do.call(ranger::ranger, c(list(x = .ranger_data(x), y = y), args))
}

.probability_matrix <- function(p, classes, ids) {
  p <- as.matrix(p)
  if (ncol(p) != length(classes) || !setequal(colnames(p), classes))
    stop("The forest returned unexpected class probabilities", call. = FALSE)
  p <- p[, classes, drop = FALSE]
  rownames(p) <- ids
  p[!is.finite(p)] <- NA_real_
  p
}

.classes <- function(p) {
  good <- rowSums(!is.finite(p)) == 0 & rowSums(p, na.rm = TRUE) > 0
  out <- rep(NA_character_, nrow(p))
  out[good] <- colnames(p)[max.col(p[good, , drop = FALSE], ties.method = "first")]
  names(out) <- rownames(p)
  factor(out, levels = colnames(p))
}
