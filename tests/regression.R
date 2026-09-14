library(vegsoupForest)

checks <- 0L
check <- function(ok) {
  checks <<- checks + 1L
  stopifnot(isTRUE(ok))
}
equal <- function(x, y, ...) {
  difference <- all.equal(x, y, ...)
  if (!isTRUE(difference))
    stop(paste(deparse(match.call()), collapse = " "), ": ", paste(difference, collapse = "; "))
  check(TRUE)
}
fails <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  check(inherits(error, "error"))
  check(grepl(pattern, conditionMessage(error), fixed = TRUE))
}
warns <- function(expr, pattern) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  check(any(grepl(pattern, messages, fixed = TRUE)))
  value
}

# Load only the extension: namespace imports must suffice for S4 and S3 dispatch.
data(barmstein, package = "vegsoup")
vp <- vegsoup::VegsoupPartition(barmstein, method = "external", clustering = c(1, 1, 1, 2, 2, 2))
set.seed(19)
before <- .Random.seed
f <- VegsoupForest(vp, num.trees = 120, seed = 42, num.threads = 1)
equal(.Random.seed, before)
check(methods::validObject(f))
check(!"package:vegsoup" %in% search())
check(identical(get("predict"), stats::predict))
equal(unname(predict(stats::lm(mpg ~ wt, data = mtcars), head(mtcars))),
      unname(stats::predict(stats::lm(mpg ~ wt, data = mtcars), head(mtcars))))
equal(probability(f), forest.model(f)$predictions, check.attributes = FALSE)
equal(rownames(probability(f)), rownames(as.matrix(vp)))
equal(names(predictions(f)), rownames(as.matrix(vp)))
equal(predict(f), predictions(f))
equal(predict(f, type = "probability"), probability(f))
equal(rowSums(probability(f)), rep(1, nrow(probability(f))), check.attributes = FALSE)
check(setequal(importance(f)$species, colnames(as.matrix(vp))))
check(all(diff(stats::na.omit(importance(f)$importance)) <= 0))
check(identical(reference(f), vp))
equal(probability(f), probability(VegsoupForest(vp, num.trees = 120, seed = 42, num.threads = 1)))
check(identical(reference(f), vp))

# Explicit training data produces fitted probabilities, distinct from OOB.
x <- as.matrix(vp, typeof = "numeric")
fitted <- probability(f, x)
check(!isTRUE(all.equal(fitted, probability(f))))
equal(fitted, probability(f, vp))
equal(fitted, probability(f, x[, rev(seq_len(ncol(x))), drop = FALSE]))
equal(fitted, probability(f, as.data.frame(x, check.names = FALSE)))
equal(fitted, probability(f, cbind(x, extra = 0)))
equal(fitted[1, , drop = FALSE], probability(f, x[1, , drop = FALSE]))
colnames.zero <- x
colnames.zero[, 1] <- 0
fails(probability(f, x[, -1, drop = FALSE]), "Missing training species")
equal(probability(f, x[, -1, drop = FALSE], missing.species = "zero"), probability(f, colnames.zero))
invalid <- x
invalid[1, 1] <- NA_real_
fails(probability(f, invalid), "finite and non-missing")
invalid[1, 1] <- Inf
fails(probability(f, invalid), "finite and non-missing")
fails(probability(f, matrix(1, 2, 2)), "Species names")
invalid <- x
colnames(invalid)[2] <- colnames(invalid)[1]
fails(probability(f, invalid), "unique")
fails(probability(f, data.frame(a = letters[1:2])), "numeric or logical")
fails(probability(f, x, predict.all = TRUE), "Prediction arguments")
fails(probability(f, unexpected = 1), "Unused arguments")

# Names that collide under make.names() or with a response variable remain distinct.
renamed <- f
special <- c("a-b", "a.b", ".class", paste0("other@", seq_len(ncol(x) - 3)))
colnames(renamed@predictors) <- special
special.x <- x
colnames(special.x) <- special
equal(probability(renamed, special.x), fitted)
equal(probability(renamed, special.x[, rev(seq_len(ncol(x))), drop = FALSE]), fitted)

pa <- VegsoupForest(vp, representation = "presence.absence", num.trees = 120,
                    seed = 42, num.threads = 1, importance = "none")
check(nrow(importance(pa)) == 0L)
check(any(grepl("predictors: 53", capture.output(show(pa)), fixed = TRUE)))
x.pa <- as.matrix(vp, typeof = "logical")
equal(pa@predictors, x.pa, check.attributes = FALSE)
equal(probability(pa, vp), probability(pa, x.pa * 5))
invalid <- x.pa
invalid[1, 1] <- -1
fails(probability(pa, invalid), "non-negative")
check(methods::is(as.partition(f), "VegsoupPartition"))
equal(as.vector(vegsoup::partitioning(as.partition(f))), as.integer(predictions(f)))

# Independent metric arithmetic: reference rows include a never-predicted class.
fixed <- f
fixed@probabilities <- matrix(c(.8, .7, .6, .9, .8, .7, .2, .3, .4, .1, .2, .3),
                              6, 2, dimnames = list(rownames(x), c("1", "2")))
fixed@predictions <- factor(rep("1", 6), levels = c("1", "2"))
v <- validate(fixed)
equal(unname(unclass(v$confusion)), matrix(c(3L, 3L, 0L, 0L), 2))
equal(v$accuracy, 0.5)
equal(v$balanced.accuracy, 0.5)
equal(v$kappa, 0)
equal(v$brier, mean(2 * c(.2, .3, .4, .9, .8, .7)^2))
check(is.na(v$by.class$precision[2]))
check(v$n == 6L && v$n.omitted == 0L)
equal(vegsoup::getK(as.partition(fixed)), 1)
equal(diagnostic(f)$validation, validate(f))

# OOB missingness must never be replaced with fitted predictions.
tiny <- warns(VegsoupForest(vp, num.trees = 1, seed = 3, num.threads = 1), "no OOB prediction")
check(anyNA(predictions(tiny)))
fails(validate(tiny), "Missing OOB predictions")
fails(as.partition(tiny), "missing OOB predictions")
fixed@probabilities[1, ] <- NA_real_
omitted <- validate(fixed, missing.action = "omit")
check(omitted$n == 5L && omitted$n.omitted == 1L)
equal(unname(omitted$omitted), 1L)
fixed@probabilities[,] <- NA_real_
fails(validate(fixed, missing.action = "omit"), "No complete predictions")

# Fixed seeds preserve RNG even when a CV request fails.
set.seed(2026)
before <- .Random.seed
cv <- validate(f, method = "cv", folds = 3, seed = 77)
equal(.Random.seed, before)
equal(cv, validate(f, method = "cv", folds = 3, seed = 77))
check(cv$n == nrow(x) && cv$n.omitted == 0)
check(all(table(cv$foldid, vegsoup::partitioning(vp)) == 1))
equal(cv$accuracy, mean(cv$predictions == factor(vegsoup::partitioning(vp))))
equal(rownames(cv$probabilities), rownames(x))
check(identical(reference(f), vp))
fails(validate(f, method = "cv", folds = 4, seed = 77), "smallest class size")
equal(.Random.seed, before)
fails(validate(f, seed = 77), "only to method = 'cv'")
fails(validate(f, method = "cv", foldid = c(1, 2)), "one non-missing fold")
fails(validate(f, method = "cv", foldid = rep(1, 6)), "at least two")
fails(validate(f, method = "cv", foldid = c(1, 1, 1, 2, 2, 2)), "omit a reference class")
equal(validate(f, method = "cv", foldid = cv$foldid, seed = 88),
      validate(f, method = "cv", foldid = rev(cv$foldid), seed = 88))

# Independently refit each fold with ranger and compare only held-out rows.
cv.explicit <- validate(f, method = "cv", foldid = cv$foldid, seed = 88)
y <- factor(vegsoup::partitioning(vp))
backend.x <- as.data.frame(x)
names(backend.x) <- paste0("species", seq_len(ncol(x)))
for (fold in unique(cv.explicit$foldid)) {
  held <- cv.explicit$foldid == fold
  manual <- ranger::ranger(x = backend.x[!held, , drop = FALSE], y = y[!held],
                           num.trees = 120, min.node.size = 1, probability = TRUE,
                           importance = "none", oob.error = FALSE, num.threads = 1,
                           seed = unname(cv.explicit$seeds[fold]))
  expected <- stats::predict(manual, data = backend.x[held, , drop = FALSE])$predictions
  equal(cv.explicit$probabilities[held, , drop = FALSE], expected, check.attributes = FALSE)
}

# Case weights must be subset with the training rows.
weighted <- VegsoupForest(vp, num.trees = 80, seed = 55, num.threads = 1,
                          case.weights = seq_len(nrow(x)))
cv.w <- validate(weighted, method = "cv", foldid = cv$foldid, seed = 91)
for (fold in unique(cv.w$foldid)) {
  held <- cv.w$foldid == fold
  manual <- ranger::ranger(x = backend.x[!held, , drop = FALSE], y = y[!held],
                           case.weights = seq_len(nrow(x))[!held], num.trees = 80,
                           min.node.size = 1, probability = TRUE, oob.error = FALSE,
                           num.threads = 1, seed = unname(cv.w$seeds[fold]))
  equal(cv.w$probabilities[held, , drop = FALSE],
        stats::predict(manual, data = backend.x[held, , drop = FALSE])$predictions,
        check.attributes = FALSE)
}

# Three-class integration on a larger real vegetation dataset.
data(windsfeld, package = "vegsoup")
vp3 <- vegsoup::VegsoupPartition(windsfeld, method = "external", clustering = rep(1:3, length.out = nrow(windsfeld)))
f3 <- VegsoupForest(vp3, representation = "presence.absence", num.trees = 80,
                    seed = 31, num.threads = 1)
cv3 <- validate(f3, method = "cv", folds = 3, seed = 31)
check(all(dim(cv3$probabilities) == c(nrow(windsfeld), 3L)))
equal(sum(cv3$confusion), nrow(windsfeld))
equal(colnames(cv3$probabilities), levels(f3@predictions))

# Sampling or argument errors fail clearly, without silently changing the model type.
fails(VegsoupForest(barmstein), "VegsoupPartition")
one <- vegsoup::VegsoupPartition(barmstein, method = "external", clustering = rep(1, 6))
fails(VegsoupForest(one), "at least two classes")
fails(VegsoupForest(vp, probability = FALSE), "managed by VegsoupForest")
fails(VegsoupForest(vp, write.forest = FALSE), "managed by VegsoupForest")
fails(VegsoupForest(vp, oob.error = FALSE), "managed by VegsoupForest")
fails(VegsoupForest(vp, typo = 5), "Unknown ranger arguments")
fails(VegsoupForest(vp, seed = 0), "positive integer")
custom <- f
custom@ranger.args$inbag <- list(rep(1, 6))
fails(validate(custom, method = "cv"), "custom inbag")

# Explicit seeds also preserve the absence of an existing RNG state.
rm(".Random.seed", envir = .GlobalEnv)
invisible(VegsoupForest(vp, num.trees = 120, seed = 42, num.threads = 1))
check(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
invisible(validate(f, method = "cv", folds = 3, seed = 42))
check(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
cat("Passed", checks, "regression checks.\n")
