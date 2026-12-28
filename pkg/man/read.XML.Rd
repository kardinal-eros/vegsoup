\encoding{UTF-8}

\name{Turboveg}

\alias{read.XML}

\title{ Read From Turboveg XML Files }

\description{
  Reads data from XML files exported from the \emph{Turboveg} data base (Hennekens
  & \enc{Schaminée}{Schaminee} 2001).
}

\usage{
read.XML(file)
}

\arguments{
  \item{ file }{
    character. Path to a XML file.
  }
}

\details{
  The way \emph{Turboveg} exports to XML is very similar to the data model of a
  \code{Vegsoup} object. The function tries to format the date field that is in the
  \emph{standard_record} tag to POSIX standard. Coordinates are not assigned
  automatically, because names of variables differ, see \sQuote{Examples}.
}

\value{
An object of class \code{\linkS4class{Vegsoup}}, or a list of such objects if the
file contains plots recorded with different cover scales.
}

\author{ Roland Kaiser }
\references{
  Hennekens, S. M. and \enc{Schaminée}{Schaminee}, J. H. J. 2001. TURBOVEG, a
  comprehensive data base management system for vegetation data. \emph{Journal of
  Vegetation Science}, \bold{12}, 589--591.
}
\examples{
file <- system.file("extdata", "turboveg.xml", package = "vegsoup")
x <- read.XML(file)
x

#	assign coordinates
names(x)

coordinates(x) <- ~ e_coord + n_coord
coordinates(x)
}
\seealso{
\code{\link{read.verbatim}}, \code{\link{plainsoup}} and \code{\link{instantsoup}}
}
\keyword{ import }

