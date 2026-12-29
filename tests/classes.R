library(vegsoup)
library(vegsoupForest)

# Names of syntaxa as class labels, comparison with vegsoup, and new plots.
messages <- function(expr) {
  out <- character()
  withCallingHandlers(expr,
    warning = function(w) { out <<- c(out, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { out <<- c(out, conditionMessage(m)); invokeRestart("muffleMessage") })
  out
}
fails <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), fixed = TRUE))
}

data(windsfeld, package = "vegsoup")
x <- windsfeld[windsfeld$association.abbr != "unc smp", ]
label <- as.character(x$association.abbr)
p <- VegsoupPartition(x, clustering = "association.abbr")
fit <- function(p, ...) VegsoupForest(p, num.trees = 300, importance = "none",
                                      seed = 1, num.threads = 1, ...)
f <- fit(p)
v <- validate(f)
stopifnot(
  identical(levels(predict(f)), sort(unique(label))),
  identical(colnames(probability(f)), partitionNames(p)),
  identical(v$by.class$class, partitionNames(p)),
  isTRUE(all.equal(v$accuracy, mean(as.character(predict(f)) == label)))
)
# Labels do not change the forest.
g <- fit(VegsoupPartition(x, clustering = partitioning(p)))
stopifnot(
  identical(levels(predict(g)), as.character(seq_len(getK(p)))),
  identical(unname(probability(f)), unname(probability(g))),
  isTRUE(all.equal(v$accuracy, validate(g)$accuracy))
)
# The order of classes follows partition numbers, not the alphabet.
q <- VegsoupPartition(x, clustering = factor(label, levels = rev(sort(unique(label)))))
stopifnot(identical(levels(predict(fit(q))), rev(sort(unique(label)))))

# Some classes are never predicted, with and without names.
for (z in list(f, g)) {
  a <- as.partition(z)
  stopifnot(
    getK(a) < getK(reference(z)),
    identical(partitionNames(a)[partitioning(a)], as.character(predict(z)))
  )
  r <- confusion(reference(z), a)
  w <- validate(z)
  stopifnot(
    isTRUE(all.equal(r$correct / 100, w$accuracy)),
    isTRUE(all.equal(r$kappa, w$kappa)),
    all(unclass(r$confusion) == unclass(w$confusion)),
    isTRUE(all.equal(accuracy(reference(z), a)$accuracy, w$accuracy))
  )
}

# A subset of the training plots gives the same result as the complete table.
fitted <- probability(f, x)
i <- c(5, 1, 30)
stopifnot(
  isTRUE(all.equal(probability(f, x[i, ]), fitted[i, ])),
  isTRUE(all.equal(probability(f, x[1, ]), fitted[1, , drop = FALSE])),
  length(messages(predict(f, x[i, ]))) == 0L
)
fails(predict(f, x[i, ], missing.species = "error"), "Missing training species (")
fails(predict(f, as.matrix(x[i, ])), "Missing training species (")
pa <- fit(p, representation = "presence.absence")
stopifnot(isTRUE(all.equal(probability(pa, x[i, ]), probability(pa, x)[i, ])))

# Settings of the training data apply.
y <- x
decostand(y) <- "hellinger"
m <- messages(r <- probability(f, y))
stopifnot(any(grepl("Use decostand of the training data", m)), isTRUE(all.equal(r, fitted)))
h <- fit(VegsoupPartition(y, clustering = "association.abbr"))
m <- messages(r <- probability(h, x[i, ]))
stopifnot(any(grepl("hellinger", m)),
          isTRUE(all.equal(r, probability(h, y)[i, ])))
stopifnot(length(messages(probability(pa, y))) == 0L)
decostand(y) <- "cap"
h <- fit(VegsoupPartition(y, clustering = "association.abbr"))
stopifnot(isTRUE(all.equal(probability(h, y[i, ]), probability(h, y)[i, ])))
decostand(y) <- "wisconsin"
h <- suppressWarnings(fit(VegsoupPartition(y, clustering = "association.abbr")))
stopifnot(any(grepl("depends on the whole data set", messages(probability(h, y)))))
y <- x
y@coverscale <- Coverscale("as.is")
y@species@data$cov <- "1"
stopifnot(any(grepl("Cover scales", messages(probability(f, y)))),
          length(messages(probability(pa, y))) == 0L)

# Species and layers that are not known.
y <- layers(x, collapse = "0l")
fails(predict(f, y), "no species in common")
y <- x[1:3, ]
n <- y@species@data$plot == rownames(y)[1]
y@species@data$abbr[n] <- paste0("unknown", seq_len(sum(n)))
tax <- taxonomy(taxonomy(y))
extra <- tax[rep(1, sum(n)), ]
extra$abbr <- extra$taxon <- paste0("unknown", seq_len(sum(n)))
y@taxonomy <- taxonomy(rbind(tax, extra))
m <- messages(r <- predict(f, y))
stopifnot(any(grepl("without any training species", m)), is.na(r[1]), !anyNA(r[-1]))
