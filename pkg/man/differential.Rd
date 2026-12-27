\encoding{UTF-8}

\name{differential}
\docType{methods}

\alias{differential}
\alias{differential,VegsoupPartition-method}

\title{
Differential Taxa of an Object of Class VegsoupPartition
}
\description{
Determines differential taxa from differences in constancy with the algorithm of Tsiripidis et al. (2009).
}
\usage{
\S4method{differential}{VegsoupPartition}(obj, min.size = 20, ...)
}
\arguments{
  \item{ obj }{
	An object inheriting from class \code{VegsoupPartition}.
  }
  \item{ min.size }{
	integer. A message names all partitions with fewer plots. Results are not affected. Defaults to 20.
  }
  \item{ \dots }{
	currently not used.
  }
}
\details{
A species is differentiating if its constancy in a partition is at least twice as high plus 20 percentage points as the constancy it is compared with. Fidelity measures (see \code{\link{fidelity}}) usually compare a partition with all other plots. The algorithm instead finds the partitions where a species has low and those where it has high constancy, and compares each partition with the mean constancy of both. It is therefore able to find species that differentiate two or more partitions together.

For each partition a species is one of

  \itemize{
	 \item \code{p:} positively differentiating
	 \item \code{n:} negatively differentiating
	 \item \code{pn:} positively-negatively differentiating, positive against partitions with \code{n} and negative against partitions with \code{p}
	 \item \code{-:} not differentiating
  }

A positively differentiating species is not necessarily differentiated against all other partitions, but only against those with \code{n} or \code{pn}.

Constancy values are not rounded. Species are evaluated separately for each layer.

The algorithm uses constancy only and does not account for the number of plots in a partition. In a partition with five plots or less, a single occurrence is sufficient if a species is absent from all others. Tsiripidis et al. (2009) demand a minimum number of plots and give 20 as an example.
}
\value{
Returns a \code{list} with three components, or \code{NULL} if there is only one partition.
\item{ differential }{
A \code{matrix} of the codes given above with species as rows and partitions as columns.
}
\item{ type }{
A \code{factor} with a value for each species: \code{full} if it is differentiating for all partitions, \code{partial} if only for some, and \code{none}.
}
\item{ constancy }{
A \code{matrix} of the constancy values (percent) used.
}
}
\references{
Tsiripidis, I., Bergmeier, E., Fotiadis, G. and Dimopoulos, P. (2009). A new algorithm for the determination of differential taxa. Journal of Vegetation Science, 20(2):233-240.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{fidelity}}, \code{\link{constancy}}, \code{\link{typical}}
}
\examples{
require(vegsoup)

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

d <- differential(x)
table(d$type)

#	species that are positively differentiating for the first partition
i <- d$differential[, 1] == "p"
round(d$constancy[i, ])
}

\keyword{ methods }
\keyword{ multivariate }
