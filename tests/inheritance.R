library(vegsoupForest)

data(barmstein, package = "vegsoup")
partition <- vegsoup::VegsoupPartition(
  barmstein, method = "external", clustering = c(1, 1, 1, 2, 2, 2)
)
forest <- VegsoupForest(partition, num.trees = 120, seed = 42,
                        importance = "none", num.threads = 1)
vegetation <- methods::as(partition, "Vegsoup")

# Test inheritance with only the extension attached to the search path.
stopifnot(
  !"package:vegsoup" %in% search(),
  methods::extends("VegsoupForest", "Vegsoup"),
  methods::is(forest, "Vegsoup"),
  !methods::is(forest, "VegsoupPartition"),
  methods::validObject(forest),
  identical(methods::as(forest, "Vegsoup"), vegetation),
  identical(dim(forest), dim(partition)),
  identical(rownames(forest), rownames(partition)),
  identical(colnames(forest), colnames(partition)),
  identical(names(forest), names(partition)),
  identical(vegsoup::species(forest), vegsoup::species(partition)),
  identical(vegsoup::sites(forest), vegsoup::sites(partition)),
  identical(vegsoup::taxonomy(forest), vegsoup::taxonomy(partition)),
  identical(vegsoup::coverscale(forest), vegsoup::coverscale(partition)),
  identical(vegsoup::decostand(forest), vegsoup::decostand(partition)),
  identical(vegsoup::layers(forest), vegsoup::layers(partition)),
  identical(forest$cov, partition$cov),
  identical(reference(forest), partition)
)

# Both S3 as.matrix() and S4 coercion must dispatch through Vegsoup.
for (typeof in c("numeric", "logical", "character")) {
  stopifnot(identical(as.matrix(forest, typeof = typeof),
                      as.matrix(partition, typeof = typeof)))
}
stopifnot(
  identical(methods::as(forest, "matrix"), as.matrix(partition)),
  identical(vegsoup::as.dist(forest), vegsoup::as.dist(partition)),
  identical(probability(forest, forest), probability(forest, partition)),
  identical(predict(forest, forest), predict(forest, partition))
)
repartition <- vegsoup::VegsoupPartition(forest, clustering = c(1, 1, 1, 2, 2, 2))
stopifnot(identical(vegsoup::partitioning(repartition), vegsoup::partitioning(partition)),
          identical(as.matrix(repartition), as.matrix(partition)))

# Training representation does not replace the inherited vegetation data.
pa.forest <- VegsoupForest(partition, representation = "presence.absence",
                           num.trees = 120, importance = "none", seed = 42,
                           num.threads = 1)
stopifnot(
  identical(as.matrix(pa.forest), as.matrix(partition)),
  identical(as.matrix(pa.forest, typeof = "logical"),
            as.matrix(partition, typeof = "logical")),
  identical(probability(pa.forest, pa.forest), probability(pa.forest, partition))
)

# Inherited transformations belong to the vegetation snapshot as well.
transformed <- vegetation
vegsoup::decostand(transformed) <- "hellinger"
transformed.partition <- vegsoup::VegsoupPartition(
  transformed, method = "external", clustering = c(1, 1, 1, 2, 2, 2)
)
transformed.forest <- VegsoupForest(transformed.partition, num.trees = 120,
                                    seed = 42, importance = "none", num.threads = 1)
stopifnot(
  identical(vegsoup::decostand(transformed.forest), "hellinger"),
  identical(as.matrix(transformed.forest), as.matrix(transformed.partition))
)

# Subsetting returns standalone data, preserving the source model and OOB rows.
original.probability <- probability(forest)
subsets <- list(
  forest[], forest[1:3, ], forest[, 1:5], forest[1:3, 1:5],
  forest[1:3, , drop = FALSE], forest[1, , drop = TRUE],
  forest[c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), ],
  forest[rownames(partition)[c(6, 2)], ]
)
expected <- list(
  vegetation[], vegetation[1:3, ], vegetation[, 1:5], vegetation[1:3, 1:5],
  vegetation[1:3, ], vegetation[1, ],
  vegetation[c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), ],
  vegetation[rownames(partition)[c(6, 2)], ]
)
for (i in seq_along(subsets)) {
  stopifnot(
    methods::is(subsets[[i]], "Vegsoup"),
    !methods::is(subsets[[i]], "VegsoupForest"),
    identical(subsets[[i]], expected[[i]])
  )
}
stopifnot(
  identical(probability(forest), original.probability),
  identical(reference(forest), partition),
  methods::validObject(forest)
)

# Inherited replacement methods must not allow stale fitted results to be used.
changed <- forest
vegsoup::decostand(changed) <- "hellinger"
stopifnot(!isTRUE(methods::validObject(changed, test = TRUE)))
for (accessor in list(predict, probability, validate, reference, importance,
                     forest.model, predictions, as.partition, diagnostic, show)) {
  error <- tryCatch({ accessor(changed); NULL }, error = identity)
  stopifnot(inherits(error, "error"),
            grepl("Inherited Vegsoup data differ", conditionMessage(error), fixed = TRUE))
}
stopifnot(methods::validObject(forest),
          identical(vegsoup::decostand(forest), vegsoup::decostand(partition)))

# The inherited slots survive serialization along with fitted results.
restored <- unserialize(serialize(forest, NULL))
stopifnot(methods::validObject(restored),
          identical(as.matrix(restored), as.matrix(forest)),
          identical(probability(restored), original.probability))

cat("Vegsoup inheritance tests passed.\n")
