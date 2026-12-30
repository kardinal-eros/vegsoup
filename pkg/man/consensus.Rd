\encoding{UTF-8}

\name{consensus}

\alias{consensus}
\alias{print.consensus}
\alias{plot.consensus}
\alias{summary.consensus}
\alias{print.summary.consensus}

\title{
Combine Partitions of Several Methods and Dissimilarities
}
\description{
Runs several clustering methods for a series of partitions, optionally with several transformations, standardizations and dissimilarities. The agreement of all partitions guides the choice of the number of partitions, and all partitions together give a joint one.
}
\usage{
consensus(x, k = 15, method = c("ward", "flexible", "pam", "kmeans", "wards",
          "fanny", "FCM", "KM", "optpart"),
          optimize = c("optsil", "remos", "optpred"),
          vegtrans = vegsoup::vegtrans(x), decostand = vegsoup::decostand(x),
          vegdist = vegsoup::vegdist(x),
          nitr = 99, seed = NULL, verbose = interactive())

\method{summary}{consensus}(object, k = object$k, ...)

\method{plot}{consensus}(x, xlab = "Number of partitions",
     ylab = "Agreement of partitions", ylim, col, legend = TRUE, ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{Vegsoup}. For the \code{plot} method a value of \code{consensus}.
  }
  \item{ object }{
	A value of \code{consensus}.
  }
  \item{ k }{
	integer. The largest number of partitions, the series starts with 2. For the \code{summary} method the number of partitions to report.
  }
  \item{ method }{
	character. Methods of \code{\link{VegsoupPartition}}.
  }
  \item{ optimize }{
	character. Each partition is used as it is, and once more after it was improved with each of these functions: \code{"\link{optsil}"}, \code{"\link{remos}"}, \code{"\link{optpred}"} or \code{"\link{opttdv}"}. The latter is slow. Use \code{"none"} to omit this step.
  }
  \item{ vegtrans, decostand, vegdist }{
	Alternatives for the settings of the same name, see \code{\link{vegtrans}}, \code{\link{decostand}} and \code{\link{vegdist}}. The default is the setting of \code{x}. Each element is an alternative, all combinations are used. \code{"none"} (or \code{NULL} in a list) stands for no transformation or standardization. Use a list if several steps make up one alternative, e.g. \code{list("pa", c("max", "total"))}.
  }
  \item{ nitr }{
	integer. The number of random data sets for the upper limit, see \code{\link{predstride}}. No limit is calculated if 0.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given. Some of the methods start at random.
  }
  \item{ verbose }{
	logical. Show a progress bar.
  }
  \item{ xlab, ylab, ylim, col }{
	Graphical parameters. \code{col} gives the colours of settings.
  }
  \item{ legend }{
	logical. Draw a legend if there are several settings.
  }
  \item{ \dots }{
	Arguments passed to \code{\link{plot.default}}, ignored by the \code{summary} method.
  }
}
\details{
If groups are distinct, different methods find the same ones, provided that the number of partitions is right. Agreement is the mean of the adjusted Rand index (\code{\link{rand}}) of all pairs of partitions. For the joint partition, plots are the more similar the more often they are together in a partition (Strehl & Ghosh 2002), this similarity is clustered with average linkage.

Agreement always has a maximum, also in data without groups. \code{\link{predstride}} therefore sets an upper limit, and the number of partitions suggested (\code{k}) is the one with the best agreement up to this limit. This is a suggestion, not a result to rely on. In simulated data with distinct groups of similar size the true number was found, but the suggestion is too low if one group is much larger than others, and a continuous gradient is divided. In relevés agreement was often best for a coarse division, or almost the same for many numbers of partitions. Have a look at all peaks in the plot.

Several settings show how much a classification depends on the treatment of cover. A useful series is \code{vegtrans = c("none", "sqrt", "^0.25", "^0")}, which reduces the weight of cover step by step down to presence/absence. In nine data sets of relevés the joint partition of these four was on average closer to the syntaxa of the authors than partitions based on cover or on presence/absence alone. The gain over \code{"^0.25"} alone was small, which is a good choice if time matters. Several settings did not help to find the number of partitions. Do not combine everything that is possible: settings that suit the data badly, such as Euclidean distances of untransformed cover, blur the result.

Settings that lead to identical dissimilarities are used only once. Note that \code{optpred} and \code{predstride} always use presence/absence, whatever the settings. \code{optpred} thus often arrives at the same partition from different settings.

\code{\link{optindval}} is not available, because its partitions differ very much from all others.
}
\value{
An object of class \code{"consensus"}, a \code{list} with components:
\item{ k }{
The number of partitions suggested, 1 if there is no evidence for any groups.
}
\item{ limit }{
The upper limit, at most the largest number of partitions. \code{NA} if \code{nitr = 0}.
}
\item{ agreement }{
A \code{data.frame} with the mean agreement of all partitions for each \code{k}.
}
\item{ within }{
A matrix with the agreement of partitions with the same setting, settings in columns.
}
\item{ between }{
The agreement of partitions with different settings, \code{NA} if there is only one.
}
\item{ members }{
A \code{data.frame} with setting, method and optimization of each partition.
}
\item{ rand }{
A matrix with the agreement of each partition (rows, as in \code{members}) with the joint partition, for each \code{k} (columns).
}
\item{ partitioning }{
A matrix with the joint partitions, plots in rows and numbers of partitions in columns.
}
\item{ partitions }{
A list with all partitions for each \code{k}, a matrix with a column for each row of \code{members}. Methods may return less than \code{k} partitions. Missing if a method failed.
}
\item{ nitr }{
The number of random data sets.
}

The \code{summary} method reports how well methods and settings agree with the joint partition. The \code{plot} method draws the agreement, a filled symbol marks the number of partitions suggested, and a dashed line the upper limit.
}
\references{
Hubert, L. and Arabie, P. (1985). Comparing partitions. \emph{Journal of Classification} \bold{2}, 193--218.

Strehl, A. and Ghosh, J. (2002). Cluster ensembles -- a knowledge reuse framework for combining multiple partitions. \emph{Journal of Machine Learning Research} \bold{3}, 583--617.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{VegsoupPartition}}, \code{\link{OptimStride}}, \code{\link{predstride}}, \code{\link{predstrength}}, \code{\link{rand}}, \code{\link{simsoup}}
}
\examples{
require(vegsoup)

#	simulated data with four groups
x <- simsoup(60, 120, k = 4, seed = 1)

#	from cover to presence/absence, use more methods and a higher value of nitr in practice
r <- consensus(x, k = 7, method = c("ward", "flexible", "pam"),
	vegtrans = c("none", "sqrt", "^0"), nitr = 19, seed = 1)
r
summary(r)
plot(r)

#	use the joint partition
y <- VegsoupPartition(x, clustering = r$partitioning[, r$k])
rand(x, y)
}

\keyword{ cluster }
\keyword{ multivariate }
