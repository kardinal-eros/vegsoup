\encoding{UTF-8}

\name{outlier}
\docType{methods}

\alias{outlier}
\alias{outlier,Vegsoup-method}

\title{ Outlier Detection }

\description{
  Identifies outliers based on mean inter-plot dissimilarity or nearest neighbour criterion.
}

\usage{
\S4method{outlier}{Vegsoup}(obj, type = c("mccune", "wildi"), thresh = 0.2, ...)
}

\arguments{
  \item{ obj }{
	A \code{Vegsoup*} object.
  }
  \item{ type }{
	See \sQuote{Details}.
  }
  \item{ thresh }{
	Threshold nearest neighbour distance for outliers. If specified it triggers
	type \code{"wildi"}.
  }
  \item{ \dots }{
	Not used.
  }
}

\details{
   For type \code{"wildi"} plots are outliers if the distance to their nearest
   neighbour is at least \code{thresh} (Wildi 2013). The distance is
   \eqn{(1 - r) / 2}, where \eqn{r} is the correlation of square root transformed
   species covers of two plots, it takes values between 0 and 1.
   A transformation set by the user (see \code{\link{vegtrans}}) replaces the square root.

   Type \code{"mccune"}, the default, uses the average Bray-Curtis dissimilarity of a plot
   to all other plots. Outliers are plots with an average more than two standard
   deviations above the mean of the averages of all plots (McCune & Grace 2002).
}

\value{
  Returns a named logical vector with a value for each plot, where outliers are
  \code{TRUE}. If \code{type = "wildi"} nearest neighbour distances are given as
  attribute \code{"distances"}. See \sQuote{Examples}.
}

\author{
  Roland Kaiser
}	

\references{
McCune, B. & Grace, J.B. 2002. Analysis of ecological communities. MjM Software design. Gleneden Beach OR, US.

Wildi, O. 2013. Data Analysis in Vegetation Ecology. 2nd ed. Wiley-Blackwell, Chichester.	
}

\seealso{
\code{\link{plotPCO}}, \code{\link{coldiss}}, \code{\link{nndist}}
}

\examples{
require(vegsoup)

data(windsfeld)
data(barmstein)
x <- barmstein

# average dissimilarity to all other plots
which(outlier(windsfeld))

# nearest neighbour criterion
( o2 <- outlier(x, type = "wildi") )

# access nearest neighbour distances 
attr(o2, "distances")

# argument thresh triggers type "wildi"
x <- windsfeld
hist(attr(outlier(x, thresh = 0.3), "distances"),
     xlab = "nearest neighbour distance", main = "")
o3 <- outlier(x, thresh = 0.3)
names(which(o3))

# drop outliers
dim(x)
dim(x[!o3, ])

# outliers marked in a diagnostic plot
plotPCO(x, thresh = 0.3)
}
\keyword{methods}

