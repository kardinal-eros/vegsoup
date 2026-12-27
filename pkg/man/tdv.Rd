\encoding{UTF-8}

\name{tdv}
\docType{methods}

\alias{tdv}
\alias{tdv,VegsoupPartition-method}

\title{
Total Differential Value of an Object of Class VegsoupPartition
}
\description{
Calculates the differential value (DiffVal) of each species and their mean, the total differential value (TDV) of a partitioning, according to Monteiro-Henriques (2025).
}
\usage{
\S4method{tdv}{VegsoupPartition}(x, ...)
}
\arguments{
  \item{ x }{
	An object inheriting from class \code{VegsoupPartition}.
  }
  \item{ \dots }{
	currently not used.
  }
}
\details{
The differential value of a species is

\deqn{\frac{1}{e} \sum_{g=1}^{k} \frac{a_g}{b_g} \frac{c_g}{d_g}}{1/e * sum(a/b * c/d)}

where the sum is over all partitions, \eqn{a}{a} is the number of occurrences in a partition and \eqn{b}{b} the number of its plots, \eqn{c}{c} is the number of plots in those other partitions where the species is completely absent, \eqn{d}{d} is the number of plots in all other partitions, and \eqn{e}{e} is the number of partitions where the species occurs.

The value is 1 if a species occurs in all plots of a single partition and nowhere else, and 0 if it occurs in all partitions, no matter how different its constancy is. In contrast to \code{\link{differential}}, a single occurrence in a partition is sufficient that a species does not count as absent there. Cover is not used.

Species are evaluated separately for each layer. Use \code{\link{opttdv}} to optimize a partitioning by its total differential value. Values of objects with different numbers of partitions are not directly comparable.
}
\value{
Returns a \code{list} with three components, or \code{NULL} if there is only one partition.
\item{ tdv }{
The total differential value, between 0 and 1.
}
\item{ diffval }{
A named vector of the differential values of all species.
}
\item{ partitions }{
A named vector with the number of partitions where a species occurs.
}
}
\references{
Monteiro-Henriques, T. (2025). TDV-optimization: A novel numerical method for phytosociological tabulation. Vegetation Classification and Survey, 6:99-127. \doi{10.3897/VCS.140466}
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{opttdv}}, \code{\link{differential}}, \code{\link{fidelity}}, \code{\link{constancy}}
}
\examples{
require(vegsoup)

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

r <- tdv(x)
r$tdv

#	species with the highest differential value
head(sort(r$diffval, decreasing = TRUE))
#	number of species by the number of partitions where they occur
table(r$partitions)

#	optimize the partitioning
tdv(opttdv(x))$tdv
}

\keyword{ methods }
\keyword{ multivariate }
