\encoding{UTF-8}

\name{predregion}

\alias{predregion}
\alias{print.predregion}
\alias{plot.predregion}

\title{
Prediction Strength Across Regions
}
\description{
Shows for each number of partitions how well the partitions of some regions are found again by a clustering of the plots of other regions. This is the prediction strength (\code{\link{predstrength}}) with halves that consist of whole regions.
}
\usage{
predregion(x, k = 10, region, size = 20, nitr = 50, method = "flexible",
     cutoff = 0.8, seed = NULL, verbose = interactive(), ...)

\method{plot}{predregion}(x, xlab = "Number of partitions", ylab = "Agreement across regions",
     ylim = c(min(0, x$strength$rand), 1), ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{Vegsoup}. For the \code{plot} method a value of \code{predregion}.
  }
  \item{ k }{
	integer. The largest number of partitions, less than the number of plots in the smallest half.
  }
  \item{ region }{
	Regions of plots, a vector with a value for each plot or the name of a variable in \code{sites(x)}. If missing, regions are the cells of a grid.
  }
  \item{ size }{
	numeric. Length of the quadratic grid cells in kilometres. Ignored if \code{region} is given.
  }
  \item{ nitr }{
	integer. The number of random splits into halves.
  }
  \item{ method }{
	Clustering method, a name or a function, see \code{\link{VegsoupPartition}}. Method \code{"external"} is not possible.
  }
  \item{ cutoff }{
	numeric. Partitions are considered to be reproducible if neither the prediction strength nor the Rand index are below this value.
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
Nearby plots are often similar, because of the same habitat, species pool or observer. If plots are divided at random, as in \code{\link{predstrength}}, both halves contain plots of the same places. A partition that is nothing but a well sampled valley is then found again. Here regions are divided at random into halves with about the same number of plots, and a partition must occur in several regions to be found again. Everything else is the same as in \code{\link{predstrength}}.

Two measures are calculated, because the prediction strength alone is not sufficient here. If a partition is missing in one of the halves, all plots of the other half may be assigned to the same partition. They all stay together, and the prediction strength is high. The adjusted Rand index (\code{\link{rand}}) of both groupings is about zero in this case. The largest \code{k} is therefore the one for which both measures reach \code{cutoff}. In simulated data with a distinct group that is confined to a single region, \code{predstrength} found two partitions, the strength across regions was still 0.77, but the Rand index only 0.06. For groups that occur in all regions both functions gave almost the same values.

Compare the result with \code{\link{predstrength}} for the same \code{method}. Similar values mean that partitions do not depend on proximity. Much lower values mean that they are bound to certain regions. This need not be an error, vicariant communities are restricted to a region too. The function can't tell these from an artefact of sampling.

If \code{region} is missing the coordinates of plots are used, and plots without coordinates are omitted with a warning. The origin of the grid is random in each iteration, results do not depend on a single position. Nearby plots on both sides of a cell boundary may still be in different halves. Choose \code{size} larger than the distance at which plots resemble each other for reasons of proximity. There should be many regions, at least four are needed. With only a few of them the number of different splits is small and halves can be of different size.

The criterion is strict. Finer divisions hardly ever reach \code{cutoff}, but their values can be compared with each other.
}
\value{
An object of class \code{"predregion"}, a \code{list} with the components described in \code{\link{predstrength}}. The \code{data.frame} \code{strength} has the additional column \code{rand}, the mean adjusted Rand index, and \code{k} is the largest number of partitions for which both measures are at least \code{cutoff}. Additional components are:
\item{ regions }{
The number of regions, the mean of all iterations for grid cells.
}
\item{ size }{
The argument used, \code{NA} if \code{region} was given.
}

The \code{plot} method draws filled symbols for values not below \code{cutoff} (dashed line).
}
\references{
Tibshirani, R. and Walther, G. 2005 Cluster validation by prediction strength. \emph{Journal of Computational and Graphical Statistics}, \bold{14}, 511--528. \doi{10.1198/106186005X59243}.

Roberts, D. R. et al. 2017 Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. \emph{Ecography}, \bold{40}, 913--929. \doi{10.1111/ecog.02881}.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{predstrength}}, \code{\link{predstride}}, \code{\link{rand}}, \code{\link{VegsoupPartition}}
}
\examples{
require(vegsoup)

#	a distinct group that occurs in a single region only
x <- simsoup(size = c(30, 70), separation = 0.4, seed = 1)
region <- ifelse(partitioning(x) == 1, 1, rep(2:11, 10))

#	it is found if halves are random, but not in other regions
predstrength(x, k = 4, nitr = 10, method = "ward", seed = 1)
r <- predregion(x, k = 4, region = region, nitr = 10, method = "ward", seed = 1)
r
plot(r)

#	cells of 100 m within a small area
data(windsfeld)
predregion(windsfeld, k = 4, size = 0.1, nitr = 5, seed = 1)
}

\keyword{ cluster }
\keyword{ multivariate }
\keyword{ spatial }
