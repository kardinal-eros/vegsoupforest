\name{VegsoupForest}
\alias{VegsoupForest}
\alias{VegsoupForest-class}
\alias{show,VegsoupForest-method}
\title{Random Forest Analysis of a Vegetation Partition}
\description{Fits a probability forest to species composition and a fixed
reference classification represented by a \code{VegsoupPartition}. Stored
predictions are out-of-bag (OOB) predictions from \pkg{ranger}.}
\usage{
VegsoupForest(x, representation = c("numeric", "presence.absence"),
             num.trees = 500, mtry = NULL, min.node.size = 1,
             importance = "permutation", seed = NULL, ...)
\S4method{show}{VegsoupForest}(object)
}
\arguments{
\item{x}{A \code{VegsoupPartition} with at least two non-missing classes.}
\item{representation}{Numeric cover values or presence/absence. Conversion uses
\code{as.matrix(x, typeof = ...)} from \pkg{vegsoup}.}
\item{num.trees}{Number of trees.}
\item{mtry}{Number of predictors considered per split; \code{NULL} uses the backend default.}
\item{min.node.size}{Minimum node size passed to \pkg{ranger}.}
\item{importance}{Importance mode, including \code{"permutation"} or \code{"none"}.}
\item{seed}{\code{NULL} or a positive integer. Explicit seeds preserve the caller's R random-number state.}
\item{...}{Named \code{ranger} fitting arguments, for example \code{num.threads},
\code{replace}, \code{sample.fraction}, or \code{case.weights}. Structural arguments
such as \code{probability}, \code{write.forest}, \code{oob.error}, \code{holdout}
and \code{na.action} are managed internally and cannot be overridden.
\code{always.split.variables} and \code{split.select.weights} are not supported.}
\item{object}{A \code{VegsoupForest}.}
}
\details{All species values must be finite and column names unique. Original
species/layer names are preserved in importance output and matched exactly for
prediction. Internal predictor IDs avoid name collisions and formula parsing.

The numeric matrix respects transformations configured in \pkg{vegsoup}.
Data-dependent transformations trigger a warning: OOB and cross-validation
operate on the fixed matrix and do not refit preprocessing. Reference classes
are also fixed. If clustering used all plots, validation measures how well the
forest reproduces that partition, not the independent validity of the clustering
or the performance of an entire clustering and preprocessing pipeline.

Too few trees or sampling without any excluded observations can leave OOB
predictions missing. Such rows remain missing and are reported, never replaced
by fitted predictions. Probability ties select the first reference level.
}
\value{An S4 \code{VegsoupForest} containing the fitted model, reference partition,
OOB classes and probabilities, importance table, predictor matrix, fit arguments,
representation and call. Use the documented accessors rather than modifying slots.}
\seealso{\code{\link{validate}}, \code{\link{probability}}, \code{\link[ranger]{ranger}}}
\examples{
data(barmstein, package = "vegsoup")
vp <- vegsoup::VegsoupPartition(barmstein, method = "external",
                               clustering = c(1, 1, 1, 2, 2, 2))
forest <- VegsoupForest(vp, representation = "presence.absence",
                        num.trees = 100, seed = 42, num.threads = 1)
forest
validate(forest)$confusion
validate(forest, method = "cv", folds = 3, seed = 42)$accuracy
}
