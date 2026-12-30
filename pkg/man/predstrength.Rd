\encoding{UTF-8}

\name{predstrength}

\alias{predstrength}
\alias{print.predstrength}
\alias{plot.predstrength}

\title{
Prediction Strength of a Series of Partitions
}
\description{
Calculates the prediction strength of Tibshirani & Walther (2005). It shows for each number of partitions how well the partitions of one half of the plots are found again by a clustering of the other half.
}
\usage{
predstrength(x, k = 10, nitr = 50, method = "flexible", cutoff = 0.8,
     seed = NULL, verbose = interactive(), ...)

\method{plot}{predstrength}(x, xlab = "Number of partitions", ylab = "Prediction strength",
     ylim = c(0, 1), ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{Vegsoup}. For the \code{plot} method a value of \code{predstrength}.
  }
  \item{ k }{
	integer. The largest number of partitions, less than half the number of plots.
  }
  \item{ nitr }{
	integer. The number of random splits into halves.
  }
  \item{ method }{
	Clustering method, a name or a function, see \code{\link{VegsoupPartition}}. Method \code{"external"} is not possible.
  }
  \item{ cutoff }{
	numeric. Partitions are considered to be reproducible if their prediction strength is not below this value.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given.
  }
  \item{ verbose }{
	logical. Show a progress bar.
  }
  \item{ xlab, ylab, ylim }{
	Axis labels and limits.
  }
  \item{ \dots }{
	Arguments passed to \code{\link{VegsoupPartition}}, for the \code{plot} method to \code{\link{plot.default}}.
  }
}
\details{
Plots are divided at random into two halves, and each half is clustered into \code{k} partitions. The plots of one half are then assigned to the nearest centroid of the partitions of the other half, as in \code{\link{predict}}. For each partition of the first half the share of pairs of plots that are also together after this assignment is calculated. The prediction strength is the lowest share of all partitions, thus a single partition that is not found again is sufficient for a low value. Both halves are used in turn, and values are averaged over halves and random splits.

Tibshirani & Walther (2005) recommend the largest \code{k} with a prediction strength of at least 0.8 to 0.9. The strength of a single partition is always 1, and \code{k = 1} is the result if there is no evidence for groups. In contrast to the paper no standard error is added to the strength before it is compared to \code{cutoff}.

The criterion is strict. In simulated data (\code{\link{simsoup}}, 100 plots) without groups, also in those with a continuous gradient, always a single partition was chosen. But more than two groups were mostly missed unless they were very distinct. Small groups are easily missed too, because only half of the plots are clustered. A low value thus does not prove that partitions are meaningless. A peak of the curve below \code{cutoff} may be worth a closer look, and so may the mean strength of plots, which does not depend on the worst partition only. See \code{\link{predstride}} for an upper limit of the number of partitions.

Partitions of a single plot have no pairs and are ignored. If a further partition merely splits off an outlier the strength may therefore remain high, and the largest \code{k} above \code{cutoff} can exceed the number of groups. The peak of the curve is then the better guide. Transformations and dissimilarities set for \code{x} are used, they are calculated once for all plots. Centroids are those of the space of principal coordinates. For method \code{"kmeans"}, which does not use dissimilarities, Euclidean distances are used for the assignment. An existing partitioning of \code{x} is ignored.
}
\value{
An object of class \code{"predstrength"}, a \code{list} with components:
\item{ strength }{
A \code{data.frame} with a row for each number of partitions \code{k}: the prediction strength (\code{strength}), its standard error over random splits (\code{se}, \code{NA} for a single split), and the mean strength of plots (\code{plots}).
}
\item{ k }{
The largest number of partitions with a strength of at least \code{cutoff}.
}
\item{ plots }{
A matrix with the strength of individual plots, plots in rows and numbers of partitions in columns. This is the mean share of the other plots of its partition a plot stays together with. Values are \code{NA} for plots that always were a partition of their own.
}
\item{ iterations }{
A matrix with the prediction strength of each random split in rows.
}
\item{ cutoff, nitr, method }{
The arguments used.
}

The \code{plot} method draws filled symbols where the strength is not below \code{cutoff} (dashed line), and bars of one standard error.
}
\references{
Tibshirani, R. and Walther, G. 2005 Cluster validation by prediction strength. \emph{Journal of Computational and Graphical Statistics}, \bold{14}, 511--528. \doi{10.1198/106186005X59243}.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{predregion}}, \code{\link{predstride}}, \code{\link{OptimStride}}, \code{\link{stable}}, \code{\link{predict}}, \code{\link{rand}}
}
\examples{
require(vegsoup)

#	four distinct groups
x <- simsoup(100, 250, k = 4, separation = 0.5, seed = 2)
r <- predstrength(x, k = 8, nitr = 10, seed = 1)
r
plot(r)

data(windsfeld)

r <- predstrength(windsfeld, k = 6, nitr = 10, method = "ward", seed = 1)
r
#	plots that are not reliably grouped with the same others
head(sort(r$plots[, 3]))
}

\keyword{ cluster }
\keyword{ multivariate }
