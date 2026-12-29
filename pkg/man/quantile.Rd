\encoding{UTF-8}

\name{quantile}
\docType{methods}

\alias{quantile}
\alias{quantile,Vegsoup-method}
\alias{quantile,VegsoupPartition-method}

\title{ Sample Quantiles for a Community Matrix }

\description{
Returns sample quantiles corresponding to the given probabilities for each species in each partition or for the whole data set.
}

\usage{
\S4method{quantile}{VegsoupPartition}(x, probs = seq(0, 1, 0.25), na.rm = FALSE, names = TRUE, type = 7,
		  coverscale = FALSE, ...)
\S4method{quantile}{Vegsoup}(x, probs = seq(0, 1, 0.25), na.rm = FALSE, names = TRUE, type = 7,
		  coverscale = FALSE, ...)
}

\arguments{
  \item{ x }{
	A \code{Vegsoup*} object.
  }
  \item{ probs }{
	numeric vector of probabilities. See \code{\link[stats:quantile]{quantile}}.
  }
  \item{ na.rm }{
	Not used. A community matrix in \pkg{vegsoup} is not allowed to have \code{NAs}!
  }
  \item{ names }{
	Not used.
  }  
  \item{ type }{
	integer between 1 and 9, selects the algorithm. See \code{\link[stats:quantile]{quantile}}.
  }
  \item{ coverscale }{
	logical. Return codes of the original scale instead of numbers. Only applies if
	\code{is.ordinal(x)} evaluates to \code{TRUE}. A standardization or transformation is ignored.
  }
  \item{ \dots }{
	Not used.
  }
}

\details{
Quantiles are calculated only from plots where a species occurs, absences are ignored. If a species is missing in a partition the value is \code{NA}.

If the input object has layers the summary statistics are calculated for each layer. If abundances are ordinal, numeric values are those defined by \code{coverscale(x)}, usually class midpoints. If \code{coverscale = TRUE} results are back converted to the ordinal scale (e.g. Braun-Blanquet scale). Note, supplying presence/absence data is supported, however, results are meaningless.

For \code{Vegsoup} objects values for the whole (unpartitioned) data set are returned.
}
\value{
An array with three dimensions: species, partitions and probabilities. Names of the latter are values of \code{probs} with prefix \code{"q"}, e.g. \code{"q0.5"} for the median.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{boxplot.stats}}, \code{\link{fivenum}}, \code{\linkS4class{Coverscale}}, \code{\link{Latex}}.
}

\examples{
require(vegsoup)

data(barmstein)
x <- VegsoupPartition(barmstein, k = 2)

x1 <- quantile(x, probs = seq(0, 1, 0.25))
dim(x1)
head(x1[ , , "q0.5"]) # median

x2 <- quantile(x, probs = c(0, 0.5, 1), coverscale = TRUE)
head(x2[ , , "q0.5"])

# all quantiles of a single species
x2["amel.oval@hl", , ]
}

\keyword{ univar }

