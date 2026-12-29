\encoding{UTF-8}

\name{accuracy}

\alias{accuracy}

\alias{accuracy,VegsoupPartition,VegsoupPartition-method}

\title{ Accuracy Statistics for Objects of class VegsoupPartition }

\description{
  \code{accuracy} takes two objects inheriting from class
  \code{'VegsoupPartition'} (\code{obj1} and \code{obj2}) and computes a
  cross-tabulation (contingency table) of reference (observed) (\code{obj1})
  vs. comparison (predicted) class memberships (\code{obj2}), and calculates
  a range of statistics about prediction accuracy.
}

\usage{
\S4method{accuracy}{VegsoupPartition,VegsoupPartition}(obj1, obj2)
}

\arguments{
	\item{ obj1 }{
	  an object of class \code{'VegsoupPartition'}.
	}

	\item{ obj2 }{
	  a second object of class \code{'VegsoupPartition'} to compare to \code{obj1}.
	  Both need the same plots.
	}
}

\details{
If partitions have names (see \code{\link{partitionNames}}) and some of them are
common to both objects, partitions are compared by name. The number of partitions
may differ. Recall is \code{NA} for partitions missing in \code{obj1}, precision for
those missing in \code{obj2}.

Otherwise partitions are compared by their numbers, and both objects need the same
number of partitions: a plot is classified correctly if it
belongs to partition 1 in both objects, and so on. Clustering methods number
partitions arbitrarily, even identical groups will appear as different if they are
numbered differently. Relabel partitions beforehand if necessary, see
\sQuote{Examples}.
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
}
}

\references{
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

accuracy(prt1, prt2)$accuracy

# find the numbering of the second object that fits best
p <- partitioningCombinations(prt1)
perm <- as.matrix(expand.grid(1:3, 1:3, 1:3))
perm <- perm[apply(perm, 1, function (x) !any(duplicated(x))), ]
a <- apply(perm, 1, function (x) mean(x[partitioning(prt2)] == partitioning(prt1)))
best <- perm[which.max(a), ]
prt2 <- VegsoupPartition(windsfeld, clustering = best[partitioning(prt2)])

accuracy(prt1, prt2)
}
\keyword{ methods }
\keyword{ multivariate }

