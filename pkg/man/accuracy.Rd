\encoding{UTF-8}

\name{accuracy}

\alias{accuracy}

\alias{accuracy,ANY-method}

\title{ Accuracy Statistics of Two Partitions }

\description{
  \code{accuracy} takes two partitions of the same plots
  (\code{obj1} and \code{obj2}) and computes a
  cross-tabulation (contingency table) of reference (observed) (\code{obj1})
  vs. comparison (predicted) class memberships (\code{obj2}), and calculates
  a range of statistics about prediction accuracy.
}

\usage{
\S4method{accuracy}{ANY}(obj1, obj2, match = FALSE)
}

\arguments{
	\item{ obj1, obj2 }{
	  objects of class \code{'\link{VegsoupPartition}'}, or vectors that give the group
	  of each plot, for example a variable of the sites data. \code{obj1} is the
	  reference. Both need the same plots, their order may differ. Vectors without names
	  are in the order of plots.
	}

	\item{ match }{
	  logical. If \code{TRUE} each partition of \code{obj2} is matched with a
	  partition of \code{obj1}, regardless of numbers and names. Defaults to
	  \code{FALSE}.
	}
}

\details{
If partitions have names (see \code{\link{partitionNames}}) and some of them are
common to both objects, partitions are compared by name. The number of partitions
may differ. Recall is \code{NA} for partitions missing in \code{obj1}, precision for
those missing in \code{obj2}. The values of vectors are names.

Otherwise partitions are compared by their numbers, and both objects need the same
number of partitions: a plot is classified correctly if it
belongs to partition 1 in both objects, and so on. Clustering methods number
partitions arbitrarily, even identical groups will appear as different if they are
numbered differently.

Use \code{match = TRUE} in this case. Partitions are matched one to one as to give
the largest possible number of correctly classified plots (Hungarian method, Kuhn
1955). Numbers of partitions may differ, those of \code{obj1} without a counterpart
have a recall of 0 and a precision of \code{NA}. Partitions that do not share any plot
are never matched. The match is chosen to fit best, thus accuracy and kappa are above the
level of chance even for random partitions, and the probabilities \code{P(lambda)} and
\code{P(tau)} would be far too small. They are \code{NA}, as are \code{d(lambda)} and
\code{d(tau)}. The adjusted index of \code{\link{rand}} is corrected for chance.

Lambda and tau can be negative, if the prediction is worse than the baseline. They are
\code{NA} if \code{obj1} has a single partition. The probabilities assume that
\code{obj2} was obtained independently of \code{obj1}. This is not the case if both
are classifications of the same species data.
}

\value{
A list with the following components:
\describe{
  \item{\code{accuracy}}{Overall prediction accuracy}
  \item{\code{recall.predicted}}{Recall of prediction for each outcome value}
  \item{\code{precision.predicted}}{Precision of prediction for each outcome value}
  \item{\code{lambda.prediction}}{lambda for prediction accuracy (improvement over baseline of always predicting mode)}
  \item{\code{tau.classification}}{tau for classification accuracy (improvement over baseline of homogeneous distribution of predicted outcomes)}
  \item{\code{d.lambda.prediction}}{d(lambda): used for calculating \code{P(lambda)}}
  \item{\code{d.tau.classification}}{d(tau): used for calculating \code{P(tau)}}
  \item{\code{p.lambda.prediction}}{P(lambda): probability of reaching \code{lambda} by chance}
  \item{\code{p.tau.classification}}{P(tau): probability of reaching \code{tau} by chance}
  \item{\code{f1.predicted}}{F1 score, the harmonic mean of recall and precision for each outcome value}
  \item{\code{kappa}}{Cohen's kappa, see \code{\link{confusion}}}
  \item{\code{confusion}}{the cross-tabulation of \code{obj1} (rows) and \code{obj2} (columns), with
    \code{match = TRUE} matched columns come first, in the order of rows}
  \item{\code{match}}{only with \code{match = TRUE}, for each partition of \code{obj1}
    the name or number of the matched partition of \code{obj2}, \code{NA} if there is none}
}
}

\references{
  Kuhn, H. W. (1955). The Hungarian method for the assignment problem.
  \emph{Naval Research Logistics Quarterly} \bold{2}, 83--97.

  Menard, Scott (1995). Applied Logistic Regression Analysis. Sage University Paper 
  Series on Quantitative Applications in the Social Sciences 07-106. Thousand 
  Oaks: Sage Publications. 
}

\author{
Adapted by Roland Kaiser for \pkg{vegsoup} from code by \emph{Antti Arppe} for
function \code{crosstable.statistics} in package \pkg{polytomous}.
}

\seealso{
\code{\link{confusion}}, \code{\link{rand}}
}

\examples{
require(vegsoup)
data(windsfeld)

prt1 <- VegsoupPartition(windsfeld, k = 3, method = "flexible")
prt2 <- VegsoupPartition(windsfeld, k = 3, method = "pam")

# numbers of partitions are arbitrary
accuracy(prt1, prt2)$accuracy

# find the partitions that correspond to each other
r <- accuracy(prt1, prt2, match = TRUE)
r$accuracy
r$match
r$confusion

# compare with the classification of the author, the number of groups differs
r <- accuracy(windsfeld$alliance, prt1, match = TRUE)
r$accuracy
r$match[!is.na(r$match)]
}
\keyword{ methods }
\keyword{ multivariate }

