\encoding{UTF-8}

\name{predict}

\alias{predict.VegsoupPartition}

\title{
Assign Plots to Existing Partitions
}
\description{
Assigns new plots to the partitions of an existing partitioning, without changing it. Without new plots each plot of the partitioning is left out in turn and assigned to the partitions made up by the others.
}
\usage{
\method{predict}{VegsoupPartition}(object, newdata, method = c("centroid", "species"),
        type = c("table", "values", "partition"), \dots)
}
\arguments{
  \item{ object }{
	An object inheriting from class \code{VegsoupPartition}.
  }
  \item{ newdata }{
	An object inheriting from class \code{Vegsoup} with the plots to be assigned. If missing, the plots of \code{object} are used, see \sQuote{Details}.
  }
  \item{ method }{
	character. \code{"centroid"} assigns plots to the partition with the nearest centroid, \code{"species"} to the partition that predicts the species list best.
  }
  \item{ type }{
	character. The type of the returned object, see \sQuote{Value}.
  }
  \item{ \dots }{
	Not used.
  }
}
\details{
Method \code{"centroid"} uses the dissimilarity, standardization and transformation set for \code{object} by \code{\link{vegdist}}, \code{\link{decostand}} and \code{\link{vegtrans}}, settings of \code{newdata} are ignored. Distances to the centroids of partitions are obtained from dissimilarities as in De \enc{Cáceres}{Caceres} et al. (2010). Centroids are the means of partitions in the space of principal coordinates, for Euclidean distances of the original data simply the mean cover values. If \code{decostand} or \code{vegdist} depend on more than a single plot or a pair of plots (e.g. \code{"wisconsin"} or \code{"gower"}), all plots are processed together and a warning is given.

Method \code{"species"} uses presence/absence and the criterion of \code{\link{optpred}}: the log-likelihood of the presences and absences of all species, given their frequencies in the partition. It does not depend on cover scales and is the natural choice for partitions obtained with \code{\link{optpred}}. If species richness of the new plots differs strongly from the partitioning, e.g. because of plot size, assignments may reflect richness.

Species are matched by abbreviation and layer. If layers were recorded in another way use \code{\link{layers}} to collapse them in both objects. Species that are not part of \code{object} are counted in column \code{unknown}. They increase the distance to all centroids, and are ignored by method \code{"species"}. Plots without any species of the partitioning are not assigned. A warning is given if the taxon names of an abbreviation differ.

Any plot is assigned to one of the partitions, even if it belongs to a vegetation type that is not covered by them. Column \code{typical} helps to find such plots. It is the share of plots in the partition that fit equally well or worse, each of them left out in turn, the assigned plot itself included. A value of 0.05 says that the plot is more remote than 95 \% of the plots of the partition. The lowest possible value is 1 / (\emph{n} + 1) for a partition of \emph{n} plots, thus small partitions can't give evidence. In trials with the data sets of the package, one partition removed at a time, only one third to one half of its plots had values of 0.1 or less. High values are therefore no proof that a plot belongs to a partition.

If \code{newdata} is missing the assignments show how well the partitions are reproduced by the respective method. As plots left out were used to create the partitions, the share of agreement tends to be too favourable for plots that are really new. Plots that form a partition of their own are always assigned to another one.
}
\value{
For type \code{"table"} a \code{data.frame} with plots in rows and columns:
\item{ partition }{
The partition assigned. Among equal values the first one is taken.
}
\item{ second }{
The second best partition.
}
\item{ margin }{
The difference between the values (see below) of both. Low values indicate transitions.
}
\item{ typical }{
The share of plots in the partition that do not fit better. Missing for partitions of a single plot.
}
\item{ unknown }{
The number of species not contained in \code{object}, only if \code{newdata} is given. Species count in each layer.
}

For type \code{"values"} a matrix with plots in rows and partitions in columns: distances to centroids, or log-likelihoods for method \code{"species"}.

For type \code{"partition"} an object of class \code{VegsoupPartition} with the plots of \code{object} and \code{newdata}, see \code{\link{bind}} for requirements. The numbers of partitions are retained, plots that can't be assigned are omitted.
}
\references{
De \enc{Cáceres}{Caceres}, M., Font, X. and Oliva, F. 2010 The management of vegetation classifications with fuzzy clustering. \emph{Journal of Vegetation Science}, \bold{21}, 1138--1151. \doi{10.1111/j.1654-1103.2010.01211.x}.

van Tongeren, O., Gremmen, N. and Hennekens, S. 2008 Assignment of \enc{relevés}{releves} to pre-defined classes by supervised clustering of plant communities using a new composite index. \emph{Journal of Vegetation Science}, \bold{19}, 525--536. \doi{10.3170/2008-8-18402}.
}
\author{
Roland Kaiser
}
\note{
Package \pkg{vegsoupForest} (\url{https://github.com/kardinal-eros/vegsoupforest}) assigns plots with random forests. The index of van Tongeren et al. (2008) is a further approach that is not implemented here.
}
\seealso{
\code{\link{VegsoupPartition}}, \code{\link{optpred}}, \code{\link{confusion}}, \code{\link{typical}}, \code{\link{bind}}
}
\examples{
require(vegsoup)

data(windsfeld)

#	classify a part of the data and assign the remaining plots
i <- seq(1, nrow(windsfeld), by = 10)
x <- VegsoupPartition(windsfeld[-i, ], k = 4)
y <- windsfeld[i, ]

predict(x, y)
predict(x, y, type = "values")

#	an object with all plots
z <- predict(x, y, type = "partition")
table(partitioning(x))
table(partitioning(z))

#	how well are partitions reproduced if plots are left out
r <- predict(x)
table(partitioning(x), r$partition)
mean(partitioning(x) == r$partition)

#	plots with an uncertain position
r[r$partition != partitioning(x) | r$typical <= 0.05, ]
}

\keyword{ cluster }
\keyword{ multivariate }
