\encoding{UTF-8}

\name{rand}

\alias{rand}

\title{
Rand Index of Two Partitions
}
\description{
Measures the agreement of two partitions of the same plots with the Rand index, by default adjusted for chance. Partitions need not correspond to each other, and their number may differ.
}
\usage{
rand(obj1, obj2, adjusted = TRUE)
}
\arguments{
  \item{ obj1, obj2 }{
	objects of class \code{\linkS4class{VegsoupPartition}}, or vectors with the group of each plot, for example a variable of the sites data.
  }
  \item{ adjusted }{
	logical. Adjust the index for chance (Hubert & Arabie 1985). The original index of Rand (1971) is returned if \code{FALSE}.
  }
}
\details{
The index considers all pairs of plots. Two partitions agree in a pair if both have the two plots in the same group, or if both have them in different groups. The original index is the proportion of such pairs. It depends on the number of partitions, and is often high even if partitions have nothing in common. The adjusted index corrects for the agreement expected by chance, given the sizes of groups, and should be preferred.

In contrast to \code{\link{confusion}} and \code{\link{accuracy}}, numbers and names of partitions do not matter. The index is symmetric, the order of \code{obj1} and \code{obj2} is irrelevant.

Plots are matched by name, their order may differ. Vectors without names must be in the order of plots of the other object. Missing values are not allowed.
}
\value{
A single number. The adjusted index is 1 for identical partitions and about 0 for random ones, it can be negative if there is less agreement than expected by chance. The original index is between 0 and 1.
}
\references{
Hubert, L. and Arabie, P. (1985). Comparing partitions. \emph{Journal of Classification} \bold{2}, 193--218.

Rand, W. M. (1971). Objective criteria for the evaluation of clustering methods. \emph{Journal of the American Statistical Association} \bold{66}, 846--850.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{confusion}}, \code{\link{accuracy}}, \code{\link{stable}}, \code{\link{consensus}}, \code{\link{simsoup}} for data with known groups
}
\examples{
require(vegsoup)

data(windsfeld)

x <- VegsoupPartition(windsfeld, k = 10, method = "flexible")
y <- VegsoupPartition(windsfeld, k = 8, method = "ward")

#	two methods and different number of partitions
rand(x, y)
rand(x, y, adjusted = FALSE)

#	compare to the syntaxa given by the author
rand(x, x$association.abbr)

#	are the true groups of simulated data found again?
z <- simsoup(60, 150, k = 3, seed = 1)
sapply(2:6, function (k) rand(z, VegsoupPartition(z, k = k, method = "ward")))
}

\keyword{ cluster }
\keyword{ multivariate }
