\name{predictions}
\alias{predictions}
\alias{predict.VegsoupForest}
\alias{probability}
\alias{importance}
\alias{forest.model}
\alias{reference}
\alias{as.partition}
\alias{diagnostic}
\title{Predict and Inspect a VegsoupForest}
\description{Access OOB results, predict new plots, or convert stored predictions
back to a vegetation partition.}
\usage{
\method{predict}{VegsoupForest}(object, newdata = NULL,
        type = c("class", "probability"),
        missing.species = c("error", "zero"), ...)
probability(object, newdata = NULL,
            missing.species = c("error", "zero"), ...)
importance(object, ...)
forest.model(object)
reference(object)
predictions(object)
as.partition(object, ...)
diagnostic(object, ...)
}
\arguments{
\item{object}{A \code{VegsoupForest}.}
\item{newdata}{\code{NULL}, a \code{Vegsoup}, a numeric/logical matrix, or a data
frame with numeric/logical species columns. Column names must identify species
exactly as in training, including layer suffixes. Numeric matrices must already
use the training cover scale and transformations. For presence/absence, positive
matrix values become one and zero stays zero; negatives are rejected.}
\item{type}{Return class factors or a matrix of class probabilities.}
\item{missing.species}{By default, missing training columns cause an error.
\code{"zero"} fills them with zeros; use only for confirmed species absences.
Additional species columns are ignored.}
\item{...}{For prediction on new data, \code{num.threads} and \code{verbose} are
passed to \code{predict.ranger}. For \code{diagnostic}, arguments are passed to
\code{validate}. Other accessors reject additional arguments.}
}
\details{Without new data, \code{predict}, \code{predictions} and \code{probability}
return stored OOB results. Supplying the training data explicitly instead returns
fitted predictions using all trees, which must not be used as a validation score.
The ordinary \code{stats::predict} generic remains available for other models.

Species columns are reordered to the training order. Returned rows preserve plot
IDs when available. All reference levels remain in probability matrices even if
no plot is predicted in a particular class. Probability ties select the first level.

\code{as.partition} calls \code{vegsoup::VegsoupPartition} with
\code{method = "external"} and \code{clustering}. That constructor renumbers
represented groups consecutively; use the original prediction factor when
reference class labels matter. Missing OOB classes prevent conversion.
}
\value{\code{predict} returns a factor or probability matrix; \code{predictions}
returns an OOB factor; \code{probability} returns a matrix. \code{importance}
returns a data frame with \code{species} and \code{importance}, sorted decreasingly
(empty when importance is disabled). Undefined backend importance values remain
missing and sort last; these can occur with very small training samples.
\code{forest.model} returns the backend
model, \code{reference} the original partition and \code{as.partition} a new
\code{VegsoupPartition}. \code{diagnostic} returns a list containing the reference,
stored OOB results, importance and the requested validation result.}
\seealso{\code{\link{VegsoupForest}}, \code{\link{validate}}}
