\encoding{UTF-8}

\name{miscellaneous functions}
\alias{compass}
\alias{singleton}
\alias{singletons}

\title{ Utility Functions }

\description{
  Translate aspects given in degrees to the points of the compass rose and
  identify partitions with a single plot.
}

\usage{
compass(x, fine = TRUE)

singleton(obj)

singletons(obj)
}

\arguments{
  \item{ x }{
	numeric vector of angular degrees (0 to 360).
}
  \item{ fine }{
	logical. If \code{TRUE} use 16 directions (N, NNE, NE, \dots), otherwise 8
	(N, NE, E, \dots).
}
  \item{ obj }{
	\code{'VegsoupPartition'} object.
}

}

\details{
  Each direction is the center of a sector of 22.5, respectively 45 degrees.
  Negative values are not allowed and missing values are reported as \code{"N"}.
}

\value{
  \item{ compass }{
	a character vector. If called without argument \code{x} a list with the
	breakpoints and associated labels.
  }
  \item{ singletons }{
	logical, \code{TRUE} if any partition has only a single plot.
  }
  \item{ singleton }{
	integer, the partitions with only a single plot.
  }
}

\author{ Roland Kaiser }

\seealso{
\code{\link{partitions}}, argument \code{polish} of \code{\link{VegsoupPartition}}
to get rid of singletons
}

\examples{
compass(c(0, 220))
compass(22, fine = FALSE)
compass(22, fine = TRUE)

# breakpoints and labels
compass(fine = FALSE)

# aspects of a data set, already given as characters
data(windsfeld)
table(windsfeld$expo)

# partitions with a single plot
x <- VegsoupPartition(windsfeld, k = 20)
singletons(x)
singleton(x)
partitions(x)[singleton(x)]
}

\keyword{ spatial }

