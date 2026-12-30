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
        richness = 0, gradient = 0, extent = 0, patchiness = 0,
        range = extent / 5, localities = 0, flora = 0, seed = NULL)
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
  \item{ extent }{
	numeric. Side length in km of the square in which plots are located, at most 1000. Plots have no coordinates if 0.
  }
  \item{ patchiness }{
	numeric. The share of plots, between 0 and 1, that are located in the area of their group. The others may be anywhere. Groups are independent of location if 0.
  }
  \item{ range }{
	numeric. Distance in km over which the spatial patterns of groups and species change, see \sQuote{Details}. Small values give a fine mosaic, high values large regions.
  }
  \item{ localities }{
	integer. The number of localities in which plots are clustered. Plots are spread over the whole square if 0.
  }
  \item{ flora }{
	numeric. Strength of regional differences in the flora that are independent of groups, a standard deviation on the logit scale. There are none if 0.
  }
  \item{ seed }{
	integer. Passed to \code{\link{set.seed}} if given.
  }
}
\details{
Each species has a probability of occurrence, drawn from a beta distribution that gives many rare and few frequent species. In each group, a random selection of species gets new probabilities, their share is set by \code{separation}. These species are more frequent or rarer than elsewhere, or hardly change. Species then occur independently of each other within groups.

Arguments \code{richness} and \code{gradient} make it more difficult to find the groups. With \code{richness} some plots are poor and others rich in species, independent of the group. With \code{gradient} the plots have a random position on a continuous gradient, independent of the group, to which species respond positively or negatively. Values of 0.7 for \code{richness} and from 0.7 to 1 for \code{gradient} are already strong.

If \code{extent} is greater than 0 plots get coordinates, by default at random. Three arguments add a spatial pattern, and can be combined:
\itemize{
  \item With \code{patchiness} each group has its own areas, together they fill the square. A group usually has several separate areas if \code{range} is much smaller than \code{extent}, and a single one if it is similar or larger. The size of areas is proportional to the size of groups. Use values below 1 for groups that are only more frequent in their areas.
  \item With \code{localities} plots are clustered, as if several plots were sampled at each site. The localities have a random position, and plots scatter around it with a standard deviation of 0.5 per cent of \code{extent}.
  \item With \code{flora} species are more frequent in some areas and rarer in others, each species in its own way and to a different degree. Plots of the same group then differ between regions, and nearby plots of different groups are more similar. This makes it more difficult to find the groups. A value of 1.5 is already strong.
}
The patterns of groups and species are smooth random surfaces. The correlation of two points is \eqn{\exp(-(d / range)^2)}{exp(-(d / range)^2)}, where \eqn{d} is their distance in km. It is 0.37 at a distance of \code{range} and 0.02 at twice that distance. The coordinates are longitude and latitude, the square is centred on 13\enc{°}{ degrees }E and 47.5\enc{°}{ degrees }N. The place has no meaning. As long as \code{flora} is 0, the same \code{seed} gives the same species in all plots, whatever the location. The effect of the spatial pattern can therefore be tested alone.

Cover values are percentages and vary at random. On average, species that are frequent in a group have higher cover there. Groups are therefore visible in cover values too, but less clearly than in presence/absence, \code{decostand(x) <- "pa"}. Use \code{\link{coverscale}(x) <- "braun.blanquet"} for another cover scale.

The number of groups is the one used to simulate the data. Whether it can be found again depends on the arguments. Small groups or those with low \code{separation} may not be recognisable by any method.
}
\value{
An object of class \code{\linkS4class{VegsoupPartition}}, partitioned into the true groups. The sites data has the variable \code{group}, and \code{gradient}, the position on the gradient, if there is one. Species that do not occur in any plot are missing, the number of species is therefore mostly lower than \code{j}. Plots have coordinates if \code{extent} is greater than 0. A plot without any species gets the most probable one.
}
\references{
Rahimi, A. and Recht, B. (2007). Random features for large-scale kernel machines. Advances in Neural Information Processing Systems, 20:1177-1184. (Method for the random surfaces)
}
\author{
Roland Kaiser
}
\seealso{
\code{\link{coenoflex}} for data along gradients without groups, \code{\link{confusion}}, \code{\link{rand}}, \code{\link{predstride}}, \code{\link{OptimStride}}, \code{\link{predregion}} for a test across regions, \code{\link{quicklook}} for a map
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

#	groups in areas of their own, in a square of 50 km
x <- simsoup(200, 150, k = 3, extent = 50, patchiness = 0.9, seed = 1)
plot(coordinates(x), col = partitioning(x), pch = 19, asp = 1.5)

#	20 localities and a different flora in each region
x <- simsoup(200, 150, k = 3, extent = 50, localities = 20, flora = 1, seed = 1)
plot(coordinates(x), col = partitioning(x), asp = 1.5)
}

\keyword{ datagen }
\keyword{ cluster }
