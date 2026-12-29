\encoding{UTF-8}

\name{simsoup}

\alias{simsoup}

\title{
Simulate Plots of a Known Number of Groups
}
\description{
Creates artificial data with \code{k} groups of plots. As the true partition is known, the data can be used to test methods of classification and criteria for the number of partitions.
}
\usage{
simsoup(i = 100, j = 250, k = 4, size, separation = 0.25,
        richness = 0, gradient = 0, seed = NULL)
}
\arguments{
  \item{ i, j }{
	integer. The number of plots (\code{i}) and species (\code{j}).
  }
  \item{ k }{
	integer. The number of groups, of equal size as far as possible. Use \code{k = 1} for data without groups.
  }
  \item{ size }{
	integer. The number of plots of each group, instead of \code{i} and \code{k}.
  }
  \item{ separation }{
	numeric. The share of species, between 0 and 1, that have an own frequency in each group. The lower the value, the more similar are the groups.
  }
  \item{ richness }{
	numeric. Variation in the number of species between plots, a standard deviation on the logit scale. There is no additional variation if 0.
  }
  \item{ gradient }{
	numeric. Strength of a continuous gradient, the standard deviation of the slopes of species on the logit scale. There is no gradient if 0.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given.
  }
}
\details{
Each species has a probability of occurrence, drawn from a beta distribution that gives many rare and few frequent species. In each group, a random selection of species gets new probabilities, their share is set by \code{separation}. These species are more frequent or rarer than elsewhere, or hardly change. Species then occur independently of each other within groups.

Arguments \code{richness} and \code{gradient} make it more difficult to find the groups. With \code{richness} some plots are poor and others rich in species, independent of the group. With \code{gradient} the plots have a random position on a continuous gradient, independent of the group, to which species respond positively or negatively. Values of 0.7 for \code{richness} and from 0.7 to 1 for \code{gradient} are already strong.

Cover values are percentages and vary at random. On average, species that are frequent in a group have higher cover there. Groups are therefore visible in cover values too, but less clearly than in presence/absence, \code{decostand(x) <- "pa"}. Use \code{\link{coverscale}(x) <- "braun.blanquet"} for another cover scale.

The number of groups is the one used to simulate the data. Whether it can be found again depends on the arguments. Small groups or those with low \code{separation} may not be recognisable by any method.
}
\value{
An object of class \code{\linkS4class{VegsoupPartition}}, partitioned into the true groups. The sites data has the variable \code{group}, and \code{gradient}, the position on the gradient, if there is one. Species that do not occur in any plot are missing, the number of species is therefore mostly lower than \code{j}. A plot without any species gets the most probable one.
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{coenoflex}} for data along gradients without groups, \code{\link{confusion}}, \code{\link{rand}}, \code{\link{predstride}}, \code{\link{OptimStride}}
}
\examples{
require(vegsoup)

x <- simsoup(60, 150, k = 3, seed = 1)
getK(x)

#	are the groups found again?
y <- VegsoupPartition(x, k = 3, method = "ward")
table(true = partitioning(x), found = partitioning(y))

#	groups of different size, species-poor and rich plots
x <- simsoup(size = c(30, 15, 5), richness = 0.5, seed = 1)
table(partitioning(x))

#	no groups, but a gradient
x <- simsoup(60, 150, k = 1, gradient = 1, seed = 1)
head(sites(x))
}

\keyword{ datagen }
\keyword{ cluster }
