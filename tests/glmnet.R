library(vegsoup)
library(vegsoupForest)

# Penalized regression as second method, and folds that hold all plots of a class.
fails <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), fixed = TRUE))
}
messages <- function(expr) {
  out <- character()
  withCallingHandlers(expr,
    warning = function(w) { out <<- c(out, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { out <<- c(out, conditionMessage(m)); invokeRestart("muffleMessage") })
  out
}

data(windsfeld, package = "vegsoup")
x <- windsfeld[windsfeld$association.abbr != "unc smp", ]
n <- table(x$association.abbr)
x <- x[x$association.abbr %in% names(n)[n >= 4], ]
decostand(x) <- "hellinger"
p <- VegsoupPartition(x, clustering = "association.abbr")
label <- factor(partitionNames(p)[partitioning(p)], levels = partitionNames(p))
set.seed(5)
before <- .Random.seed
g <- VegsoupForest(p, method = "glmnet", seed = 1, folds = 4)
stopifnot(
  identical(.Random.seed, before),
  inherits(forest.model(g), "multnet"),
  identical(levels(predict(g)), partitionNames(p)),
  isTRUE(all.equal(unname(rowSums(probability(g))), rep(1, nrow(x)))),
  setequal(importance(g)$species, colnames(x)),
  all(diff(importance(g)$importance) <= 0),
  any(grepl("glmnet", capture.output(show(g)))),
  identical(probability(g), probability(VegsoupForest(p, method = "glmnet", seed = 1, folds = 4)))
)

# Stored predictions are held-out predictions, the same folds give the same result.
v <- validate(g)
w <- validate(g, method = "cv", foldid = v$foldid)
stopifnot(
  v$method == "cv", v$n == nrow(x), v$n.skipped == 0L,
  v$accuracy > 0.6,
  isTRUE(all.equal(v$accuracy, mean(predict(g) == label))),
  isTRUE(all.equal(v$probabilities, w$probabilities)),
  isTRUE(all.equal(v$per.fold, w$per.fold)),
  isTRUE(all.equal(v$confusion, w$confusion))
)
fails(validate(g, method = "oob"), "no OOB predictions")

# Compare with glmnet, plots of all classes get the same total weight.
lambda <- g@glmnet.args$lambda
m <- as.matrix(p)
weights <- as.vector(1 / table(label)[label])
manual <- function(i) glmnet::glmnet(m[i, ], label[i], "multinomial", alpha = 0, lambda = lambda,
  weights = weights[i] / mean(weights[i]), standardize = FALSE)
fitted <- predict(manual(seq_len(nrow(m))), m, s = min(lambda), type = "response")[, , 1]
stopifnot(isTRUE(all.equal(probability(g, x), fitted, tolerance = 1e-3, check.attributes = FALSE)))
i <- c(5, 1, 30)
stopifnot(
  isTRUE(all.equal(probability(g, x[i, ]), probability(g, x)[i, ])),
  isTRUE(all.equal(probability(g, x[1, ]), probability(g, x)[1, , drop = FALSE]))
)

# Other settings
h <- VegsoupForest(p, "presence.absence", method = "glmnet", alpha = 0.5, lambda = 0.01,
                   class.weights = "equal", importance = "none", seed = 1, folds = 3)
stopifnot(nrow(importance(h)) == 0L, isTRUE(all.equal(min(h@glmnet.args$lambda), 0.01)),
          validate(h)$n == nrow(x))
fails(VegsoupForest(p, method = "glmnet", num.trees = 10), "only to method = 'ranger'")
fails(VegsoupForest(p, method = "glmnet", mtyr = 10), "Unknown arguments")
fails(VegsoupForest(p, method = "glmnet", alpha = 2), "from 0 to 1")
fails(VegsoupForest(p, method = "glmnet", lambda = -1), "positive numbers")
fails(probability(g, x, num.threads = 1), "Unused arguments")

# All plots of the first class are in block "a", which also holds plots of other classes.
one <- as.integer(label) == 1L
others <- which(label == names(which.max(table(label[!one]))))[1:3]
block <- setNames(ave(as.integer(label), label, FUN = seq_along) %% 3, rownames(x))
block[] <- c("b", "c", "d")[as.integer(block) + 1]
block[one] <- "a"
block[others] <- "a"
r <- VegsoupForest(p, num.trees = 100, importance = "none", seed = 1, num.threads = 1)
said <- messages(g <- VegsoupForest(p, method = "glmnet", foldid = block))
stopifnot(any(grepl("cannot recognize classes", said)))
for (f in list(r, g)) {
  fails(validate(f, method = "cv", foldid = block), "omit a reference class")
  said <- messages(v <- validate(f, method = "cv", foldid = block, missing.class = "omit", seed = 2))
  stopifnot(
    any(grepl(levels(label)[1], said, fixed = TRUE)),
    identical(v$skipped$class, levels(label)[1]), v$skipped$n == sum(one), v$skipped$folds == "a",
    v$n == sum(!one), v$n.skipped == sum(one), v$n.omitted == 0L,
    sum(v$confusion) == sum(!one), is.na(v$by.class$recall[1]),
    v$per.fold$n[v$per.fold$fold == "a"] == 3L,
    all(v$probabilities[block == "a", 1] == 0),
    isTRUE(all.equal(v$accuracy, mean((v$predictions == label)[!one])))
  )
}
fails(validate(g), "omit a reference class")
stopifnot(isTRUE(all.equal(suppressMessages(validate(g, missing.class = "omit"))$accuracy, v$accuracy)))
# A block that consists of skipped plots only has no scores.
block[block == "a" & !one] <- "b"
v <- suppressMessages(validate(r, method = "cv", foldid = block, missing.class = "omit", seed = 2))
stopifnot(is.na(v$per.fold$accuracy[v$per.fold$fold == "a"]), v$n == sum(!one))
# A single training plot is enough for ranger, but not for glmnet.
block[one] <- c("b", rep("a", sum(one) - 1L))
v <- suppressMessages(validate(r, method = "cv", foldid = block, missing.class = "omit", seed = 2))
stopifnot(v$n.skipped == 0L)
fails(validate(g, method = "cv", foldid = block), "single plot")
