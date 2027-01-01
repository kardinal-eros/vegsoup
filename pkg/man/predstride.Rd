\encoding{UTF-8}

\name{predstride}

\alias{predstride}
\alias{print.predstride}
\alias{plot.predstride}

\title{
Compare a Series of Partitions with Random Data
}
\description{
Shows how much each further partition improves the prediction of species lists, and how much of this improvement is obtained in random data that have no further partition. This gives an upper limit for a meaningful number of partitions, not the best one.
}
\usage{
predstride(x, k = 15, nitr = 99, seed = NULL, verbose = interactive(),
     mc.cores = 1)

\method{plot}{predstride}(x, xlab = "Number of partitions", ylab = "Gain in log-likelihood",
     log = "y", ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{Vegsoup}. For the \code{plot} method a value of \code{predstride}.
  }
  \item{ k }{
	integer. The largest number of partitions.
  }
  \item{ nitr }{
	integer. The number of random data sets for each number of partitions.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given.
  }
  \item{ verbose }{
	logical. Show a progress bar.
  }
  \item{ mc.cores }{
	integer. The number of processor cores used for random data, see \code{\link[parallel]{mclapply}}. Results do not depend on it. On Windows only one core can be used.
  }
  \item{ xlab, ylab }{
	Axis labels.
  }
  \item{ log }{
	Passed to \code{\link{plot.default}}. On a logarithmic axis values below 1 are drawn as 1, use \code{log = ""} for a linear axis.
  }
  \item{ \dots }{
	Arguments passed to \code{\link{plot.default}}.
  }
}
\details{
The criterion is that of \code{\link{optpred}}, it measures how well the species list of a plot is predicted by the other plots of its partition. It increases with almost any further partition, also in data without groups, and its maximum says nothing about the number of partitions.

For each number of partitions up to \code{k} the partition with the best criterion is searched for. The search starts from a Ward clustering of Bray-Curtis dissimilarities of presence/absence, from the partition with one partition less, one of them split, and from the partition with one partition more, two of them merged. Results may therefore change slightly with \code{k}. The method and dissimilarity set for \code{x} are not used.

Random data for the \code{k}-th partition are made from the data and the \code{k - 1} partitions found. Pairs of plots of the same partition repeatedly exchange species that occur in only one of them (curveball algorithm, Strona et al. 2014). The constancy of all species in all partitions and the number of species of all plots do not change, but within partitions species occur independently of each other. The gain by one more partition is calculated for the random data in the same way.

If the gain of the data is not higher than that of random data, there is no evidence for a further partition. The reverse is not true. Species that occur together within a partition for any other reason, first of all along a gradient without any gaps, also cause higher gains than expected. In simulated data clearly separated groups were found reliably, but a continuous gradient was always divided. In relevés the limit was mostly higher than the number of syntaxa distinguished by the authors. The number of partitions should thus be decided on other grounds, below that limit. As many numbers of partitions are tested, single p-values should not be taken too seriously.

Cover is not used, and layers count as species of their own. The bootstrap test of \emph{k} against \emph{k + 1} classes is common in latent class analysis, see McLachlan (1987).
}
\value{
An object of class \code{"predstride"}, a \code{list} with components:
\item{ gain }{
A \code{data.frame} with a row for each number of partitions \code{k} from 2: the \code{gain} of the criterion compared to one partition less, mean (\code{random}) and 95 \% quantile (\code{upper}) of the gains of random data, and \code{p.value}, the share of random data with at least the same gain, the data included.
}
\item{ score }{
The criterion for 1 to \code{k} partitions.
}
\item{ partitioning }{
A matrix with the partitions found, plots in rows and numbers of partitions in columns. Partitions may have been dissolved during the search.
}
\item{ nitr }{
The number of random data sets.
}

The \code{plot} method draws filled symbols where the gain exceeds the 95 \% quantile of random data.
}
\references{
McLachlan, G. J. 1987 On bootstrapping the likelihood ratio test statistic for the number of components in a normal mixture. \emph{Journal of the Royal Statistical Society C}, \bold{36}, 318--324. \doi{10.2307/2347790}.

Strona, G., Nappo, D., Boccacci, F., Fattorini, S. and San-Miguel-Ayanz, J. 2014 A fast and unbiased procedure to randomize ecological binary matrices with fixed row and column totals. \emph{Nature Communications}, \bold{5}, 4114. \doi{10.1038/ncomms5114}.
}
\author{
Roland Kaiser
}
\note{
Calculations take some time for large data sets, use several cores (\code{mc.cores}) or start with a low value of \code{nitr}.
}
\seealso{
\code{\link{optpred}}, \code{\link{predstrength}}, \code{\link{predregion}}, \code{\link{consensus}}, \code{\link{OptimStride}}, \code{\link{stable}}
}
\examples{
require(vegsoup)

data(windsfeld)

#	use more random data sets in practice, 99 is the default
r <- predstride(windsfeld, k = 6, nitr = 9, seed = 1)
r
plot(r)

#	use one of the partitions
x <- VegsoupPartition(windsfeld, clustering = r$partitioning[, 4])
}

\keyword{ cluster }
\keyword{ multivariate }
