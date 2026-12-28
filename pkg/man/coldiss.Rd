\encoding{UTF-8}

\name{coldiss}

\alias{coldiss}
\alias{coldiss,Vegsoup-method}

\title{
Plots of the Dissimilarity Matrix of an Object of class Vegsoup*
}
\description{
The method returns two plots corresponding to an unordered and an ordered colored matrix of dissimilarities. 
}
\usage{
\S4method{coldiss}{Vegsoup}(obj, colors, byrank = TRUE, diag = FALSE, method = "dca",
		ordered.only = FALSE, translate = FALSE, ...)
}
\arguments{
  \item{ obj }{
	An object of class \code{Vegsoup*}.
   }
  \item{ colors }{
	The number of colors, or a vector of colors. See \sQuote{Details}.
   }						  
  \item{ byrank }{
	Boolean, if \code{TRUE} create equal-sized categories, if \code{FALSE} find equal-length
	intervals.
  }						  
  \item{ diag }{
	Boolean, if \code{TRUE} annotate the diagonal of the colored matrix.
  }						  
  \item{ method }{
	Method argument passed to \code{\link{seriation}}.
  }						  
  \item{ ordered.only }{
	Only display the ordered dissimilarity matrix. Defaults to \code{FALSE}.
  }
  \item{ translate }{
	Display scientific taxon names as defined in \code{taxonomy(obj)}. Defaults to \code{FALSE}
	and only applies if additional argument \code{mode} is supplied and its value is
	\code{"R"}, setting up a \emph{R mode} analysis.
  }
  \item{ \dots }{
	Arguments passed to \code{as.dist}.
  }
}

\details{
If \code{colors} is a single integer, the argument determines the number of colors to be used with \code{\link{cm.colors}}. If \code{colors} is vector of colors longer than 1 those colors will be used. The function uses \code{\link[gclus]{dmat.color}} and \code{\link[gclus:order.single]{order.single}} in package \pkg{gclus}.

The dissimilarities are those returned by \code{\link{as.dist}(obj)} for the measure set by \code{\link{vegdist}}. Plots are ordered by \code{\link{seriation}}.
}

\note{
Currently arguments \code{colors}, \code{byrank}, \code{diag}, \code{ordered.only} and \code{translate} are not passed on by the method and have no effect. The defaults apply.
}

\author{ Roland Kaiser, implemented for vegsoup inspired by code in \code{colldiss.R} by \emph{\enc{François}{Francois} Gillet} supplied with the book Numerical Ecology with R (Borcard et al. 2011)
}

\references{
Borcard, D., Gillet, F., and Legendre, P. (2011). Numerical Ecology with R. Springer.
}
\seealso{
\code{\link[gclus]{dmat.color}} in package \pkg{gclus}, \code{\link{seriation}}, \code{\link{vegdist}}
}
\examples{
require(vegsoup)

data(barmstein)
x <- barmstein

coldiss(x) # default

# other dissimilarity
vegdist(x) <- "bray"
coldiss(x)

# order plots by a hierarchical clustering
coldiss(x, method = "hclust")

# a larger data set, all layers combined
data(windsfeld)
y <- layers(windsfeld, collapse = "0l")
decostand(y) <- "pa"
vegdist(y) <- "bray"
coldiss(y)
}
\keyword{ methods }
\keyword{ hplot }

