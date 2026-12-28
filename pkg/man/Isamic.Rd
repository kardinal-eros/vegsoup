\encoding{UTF-8}

\name{isamic}
\docType{methods}

\alias{isamic}
\alias{isamic-methods}
\alias{isamic,VegsoupPartition-method}

\title{ Indicator Species Analysis to Minimize Intermediate Constancy }

\description{
  Calculates the degree to which species are either always present or always
  absent within partitions.
}

\usage{
  \S4method{isamic}{VegsoupPartition}(x)
}

\arguments{
  \item{x}{
	\code{'VegsoupPartition'} object.
  }
}
\details{
  The value is \eqn{\frac{2}{k} \sum_{g=1}^{k} |c_g - 0.5|}{2/k * sum(|c - 0.5|)},
  where \eqn{c_g}{c} is the constancy (0 to 1) of a species in a partition and
  \eqn{k} the number of partitions. It is 1 if a species has either a constancy
  of 0 or 100 \% in all partitions and 0 if the constancy is 50 \% in all of
  them. Note, species that are present in all plots also have a value of 1.
  Constancy is obtained from \code{\link{constancy}(x)}, and is therefore rounded
  to whole percents.
}
\value{
a named vector of values between 0 and 1 for all species.
}
\author{
  Implemented for \pkg{vegsoup} following function
  \code{\link[labdsv:isamic]{isamic}} by \emph{David W. Roberts} in package
  \pkg{labdsv}.
}
\seealso{
\code{\linkS4class{VegsoupPartition}},
\code{\link{fidelity}}
}
\examples{
require(vegsoup)

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

i <- isamic(x)
summary(i)

# rare species are absent from most plots and achieve high values,
# therefore look at the constancy of frequent species with a high value
i <- i[colSums(x) > 20]
i <- head(sort(i, decreasing = TRUE))
constancy(x)[names(i), ]
}
\keyword{ methods }

