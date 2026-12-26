\encoding{UTF-8}

\name{Murdoch}
\docType{methods} 

\alias{murdoch}
\alias{murdoch-methods}
\alias{murdoch,VegsoupPartition-method}

\title{ Indicator Species Analysis by Murdoch Preference Function }

\description{
Calculates the preference of species for each partition. The function was
taken from package \pkg{optpart}.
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
  }
  \item{ type }{
	not used.
  }
  \item{ \dots }{
	not used.
  }
}

\value{
  a list with an S3 object of class \code{"murdoch"} for each partition, and the
  matrices \code{murdoch} and \code{pval} with species as rows and partitions as
  columns. There are \code{plot} and \code{summary} methods for the S3 objects.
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

data(barmstein)

murdoch(VegsoupPartition(barmstein, k = 2))

}
\keyword{ methods }

