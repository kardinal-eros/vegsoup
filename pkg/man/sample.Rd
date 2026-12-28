\encoding{UTF-8}

\name{sample}
\docType{methods}

\alias{sample}
\alias{sample,Vegsoup-method}

\alias{hcr}
\alias{hcr,Vegsoup-method}
\alias{hcr,VegsoupPartition-method}

\title{ Random Samples and Permutations for \code{Vegsoup*} Objects }

\description{
The methods take a sample of the specified size from the elements of \code{x} using either with or without replacement. Permutations and random subsamples of the input object can be performed with method \code{sample}. Heterogeneity-constrained random samples are obtained with method \code{hcr}.
}

\usage{
\S4method{sample}{Vegsoup}(x, size, replace = FALSE, prob = NULL)

\S4method{hcr}{Vegsoup}(x, size, nperm = 1000, fast = FALSE, ...)

\S4method{hcr}{VegsoupPartition}(x, size, nperm = 1000, fast = FALSE, ...)
}

\arguments{
  \item{ x }{
	\code{Vegsoup*} object.
  }
  \item{ size }{
	non-negative integer giving the number of items to choose. For \code{hcr} defaults to \code{floor(nrow(x) * 0.1)} and for \code{sample} to \code{nrow(x)}. The \code{hcr} method for class \code{VegsoupPartition} selects \code{size} plots of each partition.
  }
  \item{ replace }{
	should sampling be with replacement?
  }
  \item{ prob }{
	vector of probability weights for obtaining the elements of the vector
	being sampled.
  }
  \item{ nperm }{
	the number of random subsets. Class \code{VegsoupPartition} always uses the
	default.
  }
  \item{ fast }{
	logical. Accelerate computations using package \pkg{parallel}. Not used for
	class \code{VegsoupPartition}.
  }
  \item{ \dots }{
	additional arguments passed to \code{\link[base]{sample}}.
  }
}

\details{
See \code{\link[base]{sample}} for details. If \code{replace = TRUE} plots drawn repeatedly are contained only once, thus the object has less than \code{size} plots. Method \code{hcr} returns \emph{the most representative} subsample of specified size by selecting from \code{nperm} independent subsets the one that has the highest mean dissimilarity and the lowest variance of dissimilarities (Lengyel et al. 2011).
}

\value{
  An object of the same class as the input object.
}
\author{ Roland Kaiser, method \code{hcr} was written as a re-implementation of function \code{hcr} in package \pkg{vegclust} by Miquel De \enc{Cáceres}{Caceres} that is capable of forking parallel processes. }

\section{Warning}{
Currently \code{hcr} ranks subsets by the mean only and in opposite directions, therefore all of them are ranked equal and the first one is returned. The result is an ordinary random sample. Use \code{vegclust::hcr(as.dist(x), nout, nsampl)} for heterogeneity-constrained resampling.
}

\references{
Lengyel, A., \enc{Chytrý}{Chytry}, M., \enc{Tichý}{Tichy}, L. (2011). Heterogeneity-constrained random resampling of phytosociological databases. Journal of Vegetation Science 22: 175-183.
}
\seealso{
\code{\link[vegclust:hcr]{hcr}} in \pkg{vegclust}, \code{\linkS4class{Vegsoup}}, \code{\link{seriation}}
}

\examples{
library(vegsoup)
data(windsfeld)
x <- windsfeld

set.seed(1)
rownames(sample(x))            # order is permuted
rownames(sample(x, size = 3))  # 3 random plots

# heterogeneity-constrained random samples
# Vegsoup method
hcr(x, size = 20) 

# VegsoupPartition method
# we use base::sample to obtain 2 random partitions
p <- VegsoupPartition(x, clustering = sample(2, nrow(x), replace = TRUE))

pp <- hcr(p, size = min(table(partitioning(p))))

summary(lm(richness(pp, "sa") ~ partitioning(pp)))

# compare run times
\dontrun{
system.time(hcr(windsfeld, size = 20, nperm = 100000, fast = FALSE))
system.time(hcr(windsfeld, size = 20, nperm = 100000, fast = TRUE))
system.time(vegclust::hcr(as.dist(windsfeld), nout = 20, nsampl = 100000))
}
}
\keyword{ methods }
