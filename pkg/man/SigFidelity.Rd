\encoding{UTF-8}

\name{SigFidelity}
\docType{methods}

\alias{SigFidelity}
\alias{SigFidelity,VegsoupPartition-method}

\title{ Permutation Test for the Association of Species and Partitions }

\description{
Tests the statistical significance of the association between species and
partitions by random permutations of plots. The method is experimental.
}

\usage{
\S4method{SigFidelity}{VegsoupPartition}(obj, mode, nperm = 999, alternative = "two.sided", verbose = TRUE)
}

\arguments{
  \item{obj}{
	\code{'VegsoupPartition'} object.
}
  \item{ mode }{
	type of analysis, \code{0} or \code{1}, has to be supplied. See
	\sQuote{Details}.
  }
  \item{ nperm }{
	number of permutations. The lowest possible p-value is
	\code{1 / (nperm + 1)}, or twice as much for a two-sided test.
  }
  \item{ alternative }{
	alternative hypothesis, one of \code{"greater"}, \code{"less"} or
	\code{"two.sided"}.
  }
  \item{ verbose }{
	print a progress bar and the time used.
  }
}

\details{
The test uses the species matrix returned by \code{\link{as.matrix}(obj)}. Set
\code{decostand(obj) <- "pa"} to test presence/absence data.

\code{mode = 0} uses the sum of species abundances in each partition (site based
test). \code{mode = 1} uses the mean abundance in each partition divided by the
sum of the means of all partitions (group based test). It should be preferred if
partitions differ in size. The association of species and partitions is
\emph{positive} if a species is more abundant than expected
(\code{alternative = "greater"}).

Since a species is tested against all partitions, the p-value of the partition
with the strongest association is corrected for multiple testing according to
Sidak, \eqn{1 - (1 - p)^k}, where \eqn{k} is the number of partitions.
}

\value{
  Invisibly returns a list with two components
  \item{ stat }{
	matrix of uncorrected p-values with species as rows and partitions as columns.
  }
  \item{ sidak }{
	\code{data.frame} with columns \code{best}, the partition with the lowest
	p-value, and \code{p.Sidak}, the corrected p-value. Species are in the order
	of \code{stat}.
  }
}

\references{
De \enc{Cáceres}{Caceres}, M. and Legendre, P. (2009). Associations between species and groups of sites: indices and statistical inference. Ecology, 90(12):3566-3574.
}

\author{
Adapted from function \code{signassoc} of package \pkg{indicspecies} by \emph{Miquel De \enc{Cáceres}{Caceres} Ainsa}.
}

\seealso{
\code{\link{fidelity}}, \code{\link{FisherTest}}
}

\examples{
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 3)

set.seed(1)
r <- SigFidelity(x, mode = 1, nperm = 199, alternative = "greater", verbose = FALSE)

# species with a significant association
s <- data.frame(species = rownames(r$stat), r$sidak)
s <- s[s$p.Sidak < 0.05, ]
nrow(s)
table(s$best)
head(s)
}

\keyword{ methods }
