\encoding{UTF-8}

\name{Latex}
\docType{methods}

\alias{Latex}
\alias{Latex,VegsoupPartition-method}

\title{ Typesetting Tables in LaTeX }
\description{
  Writes synoptic tables, summaries of partitions, vegetation tables and tables
  of sites data to a file to be compiled by \acronym{LaTeX}.
}
\usage{
\S4method{Latex}{VegsoupPartition}(obj, choice = "species", recursive = FALSE, file,
	mode = 1,
	p.max = .05,
	stat.min = NULL,
	constancy.min = 95,
	taxa.width = "60mm",
	col.width = "5mm",
	footer.width = "150mm",
	footer.threshold = 1,
	molticols.footer = 2,
	use.letters = FALSE,
	caption.text = NULL,
	quantile.select = c(1, 3, 5),
	coverscale = FALSE,
	sep = "/",
	sites.columns = names(obj),
	newpage = TRUE,
	template = FALSE,
	verbose = FALSE, ...)
}

\arguments{
  \item{ obj }{
	\code{'VegsoupPartition'} or \code{'VegsoupPartitionFidelity'} object.
  }
  \item{ choice }{
	character. Either \code{"species"} or \code{"sites"}, partial matches allowed.
  }
  \item{ recursive }{
	logical. If \code{TRUE}, loop over partitions and create standalone tables for each
	partition. If \code{FALSE}, the default, summarize information in a single table.
  }
  \item{ file }{
	character. Output filename, the file extension \file{.tex} is added if it is
	missing. If no name is given a default filename is chosen depending on
	arguments \code{choice} and \code{recursive} and the file is written to the
	working directory.
  }
  \item{ mode }{
	integer. Only applies for \code{choice = "species"} and \code{recursive = FALSE}.
	\code{mode = 1} will typeset a species by partition table ordered by fidelity.
	\code{mode = 2} will typeset a summary table for each partition.
	See \sQuote{Details}.
  }
  \item{ p.max }{
	numeric. Threshold value for the Fisher test, a diagnostic species must have
	a lower p-value.
  }
  \item{ stat.min }{
	numeric. Threshold value of the fidelity statistic. If \code{NULL} a suitable
	value is guessed for the default statistic \code{"r.g"}. Supply a value for any
	other method of \code{\link{fidelity}}, otherwise no species is treated as
	diagnostic.
  }
  \item{ constancy.min }{
	numeric. Threshold value of the constancy of a species(-layer replicate) to be
	considered as constant. Only applicable if \code{mode = 2}.
  }
  \item{ taxa.width }{
	character. \acronym{LaTeX} length, the width of the taxon column.
  }
  \item{ col.width }{
	character. \acronym{LaTeX} length, the width of all other columns. Recycled as necessary.
  }
  \item{ footer.threshold }{
	integer. Species with fewer occurrences are listed in the footer of the
	table instead of the table body. The default retains all species in the table.
  }
  \item{ molticols.footer }{
	integer. Number of columns to typeset species meeting conditions implied
	by \code{footer.threshold}.
  }
  \item{ footer.width }{
	character. \acronym{LaTeX} length, the width of the footer.
  }
  \item{ quantile.select }{
	numeric index to select from the five quantiles returned by
	\code{\link{quantile}}, i.e. minimum, lower quartile, median, upper quartile
	and maximum of species cover. Only applicable if \code{mode = 2}.
  }
  \item{ caption.text }{
	character. Additional text pasted into the automatically generated table
	caption.
  }
  \item{ sites.columns }{
	character. Columns of the sites data to be summarized. Only applicable if
	\code{mode = 2}.
  }
  \item{ use.letters }{
	logical. Label partitions with letters instead of numbers. Letters are always
	used if there are more than 10 partitions.
  }
  \item{ verbose }{
	logical. Print messages on screen.
  }
  \item{ sep }{
	character. Separator for the quantiles of cover.
  }
  \item{ coverscale }{
	logical. Express quantiles as codes of the ordinal cover scale of the object
	if applicable.
  }
  \item{ newpage }{
	logical. Insert a \acronym{LaTeX} newpage command after each table. Only
	applicable if \code{mode = 2}.
  }
  \item{ template }{
	logical. Enclose the table in a complete \acronym{LaTeX} document (see
	\code{\link{template}}) that can be compiled without changes.
  }
  \item{ \dots }{
	arguments passed to \code{\link{fidelity}} if object is not of class
	\code{'VegsoupPartitionFidelity'}.
  }
}
\details{
  There are four types of output:
  \describe{
	\item{\code{Latex(obj)}}{
	  a synoptic table of all partitions. Species are ordered by the partition
	  they are diagnostic for according to the fidelity statistic (arguments
	  \code{p.max} and \code{stat.min}).
	}
	\item{\code{Latex(obj, mode = 2)}}{
	  a table for each partition with typical plots, constancy and quantiles of
	  species cover, and a summary of the sites data.
	}
	\item{\code{Latex(obj, recursive = TRUE)}}{
	  a vegetation table with single plots for each partition, each in a separate
	  file. Argument \code{file} is the first part of the file names, it is
	  followed by \file{species1.tex} and so on. The file ending in
	  \file{species.tex} inputs all tables. Arguments in
	  \code{\dots} are passed to \code{\link{seriation}}.
	}
	\item{\code{Latex(obj, choice = "sites")}}{
	  a table of the sites data of all plots ordered by partitions.
	}
  }
  Separate tables of the sites data for each partition
  (\code{choice = "sites"} and \code{recursive = TRUE}) are not implemented.

  Synoptic tables give the constancy of species. Asterisks mark the significance
  of Fisher's exact test (* p <= 0.05, ** p <= 0.01, *** p <= 0.001).

  Fidelity values are taken from objects of class \code{'VegsoupPartitionFidelity'}.
  Objects of class \code{'VegsoupPartition'} are promoted to this class by
  calling \code{\link{fidelity}} with its default arguments, the arguments can
  be supplied with \code{\dots}.

  Package \pkg{Hmisc} needs to be installed. The tables use the \acronym{LaTeX}
  packages longtable and booktabs, multicol if species are listed in a footer with
  several columns, and graphicx for vegetation tables with single plots. All of
  them are loaded by the template.
}
\value{
  Besides writing the file, for \code{choice = "species"} and
  \code{recursive = FALSE} the method invisibly returns a \code{"list"}:
  \item{ table }{
	The main table. For \code{mode = 2} a list of subtables for each partition
   (cluster).
  }
  \item{ footer.sites }{
	Additional lines for table footer, only for \code{mode = 2}.
  }
  \item{ footer.species }{
	Additional lines for table footer, giving species excluded from the table.
  }
}
\author{ Roland Kaiser }
\seealso{
\code{\link{write.verbatim}}, \code{\link{fidelity}}, \code{\link{quantile}},
\code{\link{typical}}, \code{\link{template}}
}
\examples{
require(vegsoup)

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 2, method = "flexible")

if (requireNamespace("Hmisc", quietly = TRUE)) {
  file <- tempfile(fileext = ".tex")

  # synoptic table with an index of your choice
  f <- fidelity(x, method = "IndVal.g", verbose = FALSE)
  tex <- Latex(f, file = file, stat.min = 0.25, footer.threshold = 3)
  print(tex$table[1:5, ])

  # the file can be included in a document, or compiled if a template is used
  Latex(f, file = file, stat.min = 0.25, template = TRUE)
  print(head(readLines(file)))

  # summary for each partition
  Latex(f, file = file, stat.min = 0.25, mode = 2,
        sites.columns = c("altitude", "slope"))
}
}
\keyword{ methods }

