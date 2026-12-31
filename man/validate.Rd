\name{validate}
\alias{validate}
\title{Out-of-Bag or Cross-Validated Classification Performance}
\description{Evaluate fixed reference classes against held-out forest predictions.}
\usage{
validate(object, method = c("oob", "cv"), folds = 5,
         foldid = NULL, seed = NULL,
         missing.action = c("error", "omit"),
         missing.class = c("error", "omit"), ...)
}
\arguments{
\item{object}{A \code{VegsoupForest}.}
\item{method}{Use stored OOB predictions or refit the model in cross-validation. For
models fitted with \code{method = "glmnet"} there are no OOB predictions, and the stored
cross-validated predictions are used if neither \code{method}, \code{folds},
\code{foldid} nor \code{seed} are given.}
\item{folds}{Number of stratified folds, from two to the smallest reference class
size. Used for CV when \code{foldid} is \code{NULL}.}
\item{foldid}{Optional vector assigning each plot to a fold, enabling predefined
or spatially blocked splits. Unnamed vectors follow training row order. Named
vectors must match all plot IDs exactly and are aligned by name. At least two
folds are required, and every training complement must contain every reference
class unless \code{missing.class = "omit"}. This argument takes precedence over \code{folds}.}
\item{seed}{Positive integer or \code{NULL}, for CV fold generation and forest
seeds. An explicit seed preserves the caller's R random-number state.}
\item{missing.action}{By default, missing predictions cause an error.
\code{"omit"} explicitly excludes them from metrics and reports their indices
and count. Evaluation fails if no complete predictions remain.}
\item{missing.class}{By default, a class without plots in the training data of a fold
causes an error, as its held-out plots cannot be recognized. \code{"omit"} excludes these
plots from metrics and reports them in \code{skipped} and by a message. This happens if
all plots of a class are in a single fold, for example if a syntaxon is known from one
data set only and folds are data sets. The plots still serve as training data for other
folds, and other plots assigned to the class count as errors. For models fitted with
\code{method = "glmnet"} two training plots are needed.}
\item{...}{Reserved; additional arguments are rejected.}
}
\details{Each plot is predicted once in CV by a forest trained on the other folds.
Reference class labels are retained without constructing or renumbering subset
partitions. Fitting parameters are reused, with a new seed per fold. Importance
and OOB calculation are disabled for these temporary forests. Case weights are
subset to training rows; custom \code{inbag} specifications are rejected for CV.

Validation operates on the already converted species matrix and the fixed
reference partition. Preprocessing and clustering are not refitted within folds.
Full-pipeline evaluation requires an external training-only workflow. Random
folds do not enforce spatial independence; use an appropriate \code{foldid}.

Confusion rows are reference classes and columns are predicted classes. All
levels are retained, including classes never predicted. Accuracy is the fraction
correct. Balanced accuracy is the mean class recall over represented reference
classes. Kappa uses the observed marginal distributions and is \code{NA} when
expected agreement equals one. The multiclass Brier score is the mean of the
sum of squared probability errors over all classes (range zero to two); it is
not the backend's \code{prediction.error}. Precision is \code{NA} for a class
never predicted; recall is \code{NA} when no reference plots remain in that class.
}
\value{A list with \code{method}, \code{confusion}, \code{accuracy},
\code{balanced.accuracy}, \code{kappa}, \code{brier}, \code{by.class} (class,
support, recall, precision), \code{n}, \code{n.omitted}, \code{omitted} (row
indices), \code{n.skipped}, \code{predictions}, and \code{probabilities}. CV additionally returns
\code{foldid}, the per-fold \code{seeds}, a \code{per.fold} metrics table,
and \code{skipped}, a data frame with \code{class}, number of plots \code{n} and
\code{folds} of plots excluded by \code{missing.class = "omit"}.
Overall CV metrics pool all held-out predictions rather than averaging fold scores.}
\seealso{\code{\link{VegsoupForest}}, \code{\link{predictions}}}
