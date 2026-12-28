\encoding{UTF-8}

\name{template}
\alias{template}

\title{ LaTeX Template for Vegetation Tables }

\description{
Returns a LaTeX document that can be used to typeset tables created by \code{\link{Latex}}.
}

\usage{
template()
}

\details{
The document is stored as file \file{template.tex} in folder \file{extdata} of the installed package. It loads the packages needed for the tables, e.g. \emph{longtable} and \emph{booktabs}. The files created by \code{\link{Latex}} have to be inserted in the document environment by \code{\\input}.
}

\value{
A \code{character} vector with an element for each line.
}

\author{ Roland Kaiser }

\seealso{
\code{\link{Latex}}
}

\examples{
template()

# save to a file
file <- file.path(tempdir(), "tables.tex")
writeLines(template(), file)
}

\keyword{ utilities }

