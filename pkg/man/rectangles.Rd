\encoding{UTF-8}

\name{rectangles}
\docType{methods}

\alias{rectangles}
\alias{rectangles,VegsoupPartition-method}

\title{ Plot Matrix Dimensions }

\description{
  Retrieves the number of species and sites for each partition and plots a box according to its dimension.
}

\usage{
\S4method{rectangles}{VegsoupPartition}(obj, plot = TRUE, ...)
}

\arguments{
  \item{ obj }{
	\code{'VegsoupPartition'} object.
  }
  \item{ plot }{
	If \code{TRUE} create a plot, otherwise just return a matrix of partition
	dimensions used to create boxes. Defaults to \code{TRUE}.
  }
  \item{ \dots }{
	graphical parameters. See \sQuote{Details}.
  }
}
\details{
A lying box indicates a species poor and an upright box a species rich partition.
Graphical parameters are only passed to \code{\link{rect}}. The function adds a
rug-like line to mark partitions that contain only one plot. See argument
\code{polish} in function \code{\link{VegsoupPartition}} to get rid of
singletons in your analysis.
}

\value{
Returns a \code{matrix} with a row for each partition. The first column gives
the number of plots, the second the number of (pseudo-)species and the third,
column \code{p}, the partition.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{partitions}}, \code{\link{richness}}, \code{\link{plot-methods}}
}
\examples{
require(vegsoup)

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 20)

rectangles(x)
#   add color to the boxes
rectangles(x, col = rgb(0,0,0,0.2))
#   return matrix only
r <- rectangles(x, plot = FALSE)
head(r)

# use polish = TRUE to merge singletons
x <- VegsoupPartition(windsfeld, k = 10, polish = TRUE)

#   add fancy colors to the boxes
require(RColorBrewer)
rectangles(x, plot = TRUE,
		   col = rgb(0,0,0,0.2),
		   border = RColorBrewer::brewer.pal(getK(x), "Spectral"),
		   lwd = 2)
}
\keyword{ methods }
\keyword{ hplot }

