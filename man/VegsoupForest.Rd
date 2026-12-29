\name{VegsoupForest}
\alias{VegsoupForest}
\alias{VegsoupForest-class}
\alias{show,VegsoupForest-method}
\alias{[,VegsoupForest,ANY,ANY,ANY-method}
\alias{[,VegsoupForest,ANY,ANY,missing-method}
\title{Random Forest Analysis of a Vegetation Partition}
\description{Fits a probability forest to species composition and a fixed
reference classification represented by a \code{VegsoupPartition}. Stored
predictions are out-of-bag (OOB) predictions from \pkg{ranger}.}
\usage{
VegsoupForest(x, representation = c("numeric", "presence.absence"),
             num.trees = 500, mtry = NULL, min.node.size = 1,
             importance = "permutation", seed = NULL, ...)
\S4method{show}{VegsoupForest}(object)
\S4method{[}{VegsoupForest,ANY,ANY,ANY}(x, i, j, ..., drop = TRUE)
}
\arguments{
\item{x}{For construction, a \code{VegsoupPartition} with at least two
non-missing classes. For subsetting, a \code{VegsoupForest}.}
\item{i, j}{Plot and species indices, using the \pkg{vegsoup} subsetting interface.}
\item{drop}{Accepted for subsetting; the result is always a \code{Vegsoup}.}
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
\code{always.split.variables} and \code{split.select.weights} are not supported.
For subsetting, additional arguments are forwarded to \pkg{vegsoup}.}
\item{object}{A \code{VegsoupForest}.}
}
\details{The class directly extends \code{Vegsoup}. Inherited slots contain the
vegetation data from the reference partition, including species, sites,
taxonomy, cover scale, transformations, layers and spatial data. Standard
\pkg{vegsoup} accessors and conversions therefore work on the forest object.
\code{as(forest, "Vegsoup")} extracts a plain vegetation object.

Subsetting \code{forest[i, j]} returns a plain \code{Vegsoup}; fitted results
belong to the complete training data. Make data edits on a separate vegetation
object or reference partition and refit. Forest accessors check that inherited
data still match the reference, rejecting modified fitted objects. After
upgrading from the earlier class definition, restart R and recreate forest
objects with the constructor to populate the inherited slots.

Matrix conversion uses the inherited vegetation representation, independently
of the forest's predictor representation: \code{as.matrix(forest)} returns
numeric data even for a presence/absence forest. Request \code{typeof = "logical"}
for the presence/absence matrix.

Class labels are the names of partitions (\code{vegsoup::partitionNames}), for
example names of syntaxa if the partition was created from a variable of the sites
data, or else the numbers of partitions. Their order is that of the numbers.

All species values must be finite and column names unique. Original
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
\value{An S4 \code{VegsoupForest} extending \code{Vegsoup}, with the fitted model, reference partition,
OOB classes and probabilities, importance table, predictor matrix, fit arguments,
representation and call. Subsetting returns a \code{Vegsoup}.
Use the documented accessors rather than modifying slots.}
\seealso{\code{\link{validate}}, \code{\link{probability}}, \code{\link[ranger]{ranger}}}
\examples{
data(barmstein, package = "vegsoup")
vp <- vegsoup::VegsoupPartition(barmstein, method = "external",
                               clustering = c(1, 1, 1, 2, 2, 2))
forest <- VegsoupForest(vp, representation = "presence.absence",
                        num.trees = 100, seed = 42, num.threads = 1)
forest
methods::is(forest, "Vegsoup")
dim(forest)
vegsoup::sites(forest)
dim(forest[1:3, ])
validate(forest)$confusion
validate(forest, method = "cv", folds = 3, seed = 42)$accuracy
}
