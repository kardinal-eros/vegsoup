\encoding{UTF-8}

\name{Murdoch}
\docType{methods} 

\alias{murdoch}
\alias{murdoch-methods}
\alias{murdoch,VegsoupPartition-method}

\title{ Indicator Species Analysis by Murdoch Preference Function }

\description{
Calculates the preference of species for each partition and its probability. The
function was taken from package \pkg{optpart}.
}

\usage{
\S4method{murdoch}{VegsoupPartition}(x, minplt, type, ...)
}

\arguments{
  \item{ x }{
	\code{'VegsoupPartition'} object.
  }
  \item{ minplt }{
	integer. Minimum number of plots a species has to occur in, defaults to 1.
	Higher values are only possible if all species comply. Drop rare species
	before, see \sQuote{Examples}.
  }
  \item{ type }{
	not used, must be missing.
  }
  \item{ \dots }{
	not used.
  }
}

\details{
  The preference is \eqn{\log(\frac{p}{a} \frac{n_a}{n_p})}{log(p/a * na/np)},
  where \eqn{p}{p} and \eqn{a}{a} are the number of occurrences of a species
  within and outside of a partition, and \eqn{n_p}{np} and \eqn{n_a}{na} the
  number of plots within and outside. It is positive for species that prefer the
  partition, \code{Inf} if a species occurs in that partition only, and
  \code{-Inf} if it is absent from it. The probability of a result that extreme
  is obtained from the hypergeometric distribution.

  The method is not applicable to objects with a single partition or if there are
  partitions with a single plot (see \code{\link{singletons}}).
}

\value{
  a list with an S3 object of class \code{"murdoch"} for each partition, and the
  matrices \code{murdoch} and \code{pval} with species as rows and partitions as
  columns. There are \code{plot} and \code{summary} methods for the S3 objects.
}

\references{
  Murdoch, W.W. (1969). Switching in general predators: experiments on predator
  specificity and stability of prey populations. Ecological Monographs,
  39:335-354.
}

\author{
  Implemented for \pkg{vegsoup} using function \code{murdoch} by \emph{David W.
  Roberts}, taken from package \pkg{optpart}.
}

\seealso{
\code{\linkS4class{VegsoupPartition}},
\code{\link{fidelity}}
}
\examples{
require(vegsoup)

data(windsfeld)
# drop rare species
x <- windsfeld[ , colSums(windsfeld) >= 5]
x <- VegsoupPartition(x, k = 3)

m <- murdoch(x)
head(m$murdoch)
head(m$pval)

# significant species of the first partition
summary(m[["1"]], pval = 0.001)
plot(m[["1"]])
}
\keyword{ methods }

