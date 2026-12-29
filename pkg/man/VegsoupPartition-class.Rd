\encoding{UTF-8}

\name{VegsoupPartition-class}
\Rdversion{1.1}
\docType{class}

\alias{VegsoupPartition-class}

\title{ VegsoupPartition Class }

\description{
  Class \code{"VegsoupPartition"} is a class directly extending class
  \code{\linkS4class{Vegsoup}} and represents a partitioning of an object into
  clusters.
}

\section{ Objects from the Class }{
  Objects can be created by calls of the form \code{new("VegsoupPartition",
  ...)} where \dots expand to the slots. It is strongly advisable to use the
  class creator function \code{\link{VegsoupPartition}}.
}

\section{ Slots }{
  \describe{
	\item{\code{part}:}{
	  Object of class \code{"integer"}
	  giving the partitioning (clustering) vector, named by plots.
	}
	\item{\code{partitioning.method}:}{
	  Object of class \code{"character"}
	  giving the method that was used to create the object.
	}
	\item{\code{k}:}{
	  Object of class \code{"integer"}
	  giving the number of partitions.
	}
	\item{\code{labels}:}{
	  Object of class \code{"character"}
	  giving the names of partitions in the order of their numbers, empty if there
	  are none. See \code{\link{partitionNames}}.
	}
  }
}
\section{ Extends }{
  Class \code{"VegsoupPartition"} extends \code{"\linkS4class{Vegsoup}"}
  directly and all methods defined for the latter class apply.
}
\section{ Methods }{
  Methods defined for class \code{"VegsoupPartition"} include the following:
  \describe{
%% 1
  \bold{ 1) Getter methods }
	\item{partitioning}{
	  \code{signature(x = "VegsoupPartition")}:
	  Return the partitioning (clustering) vector.
	  See \code{\link{partitioning}}.
	}
	\item{getK}{
	  \code{signature(x = "VegsoupPartition")}:
	  Return the number of partitions (clusters).
	  See \code{\link{getK}}.
	}
	\item{partitions}{
	  \code{signature(x = "VegsoupPartition")}:
	  Return the number of plots in each partition.
	  See \code{\link{partitions}}.
	}
%% 2
  \bold{ 2) Indexing }
	\item{[}{
	  \code{signature(x = "VegsoupPartition", i = "ANY", j = "ANY")}:
	  Traditional row and column indexing. Subsetting also affects slots
	  \emph{'part'} and \emph{'k'}. If all plots of a partition are dropped,
	  the remaining partitions are numbered consecutively.
	}
	\item{partition}{
	  \code{signature(x = "VegsoupPartition")}:
	  Extract one or several partitions by their number.
	  See \code{\link{partition}}.
	}
%% 3
  \bold{ 3) Modify the partitioning or the order of plots and species }
	\item{isolate}{
	  \code{signature(x = "VegsoupPartition")}:
	  Move plots to a new partition.
	  See \code{\link{isolate}}.
	}
	\item{reorder}{
	  \code{signature(x = "VegsoupPartition")}:
	  Renumber partitions according to a dendrogram.
	  See \code{\link{reorder}}.
	}
	\item{seriation}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Modify an object's internal order as to reflect a vegetation table.
	  See \code{\link{seriation}}.
	}
	\item{decostand<-, vegdist<-}{
	  \code{signature(x = "VegsoupPartition")}:
	  Change the standardization or the dissimilarity measure and recompute the
	  partitioning. See \code{\link{decostand}} and \code{\link{vegdist}}.
	}
%% 4
  \bold{ 4) Object summary and print methods }
	\item{summary}{
	  \code{signature(object = "VegsoupPartition")}:
	  Summary method for \code{"VegsoupPartition"} objects.
	  See \code{\link{summary}}.
	}
	\item{head}{
	  \code{signature(x = "VegsoupPartition")}:
	  Species matrix of typical plots.
	  See \code{\link{head}}.
	}
%% 5
  \bold{ 5) Cluster optimization methods }
	\item{optindval}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Optimize partition by maximizing Dufrene and Legendre's Indicator
	  value.
	  See \code{\link{optindval}}.   
	}
	\item{optsil}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Optimize partition by maximizing mean silhouette width of partitions.
	  See \code{\link{optsil}}.
	}
	\item{remos}{
	  \code{signature(x = "VegsoupPartition")}:
	  Reallocate plots with low silhouette widths.
	  See \code{\link{remos}}.
	}
	\item{opttdv}{
	  \code{signature(x = "VegsoupPartition")}:
	  Optimize partition by maximizing the total differential value.
	  See \code{\link{opttdv}}.
	}
	\item{optpred}{
	  \code{signature(x = "VegsoupPartition")}:
	  Optimize partition by maximizing the prediction of species lists of plots that are left out.
	  See \code{\link{optpred}}.
	}
%% 6
  \bold{ 6) Table Summaries }
	\item{contingency}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Contingency table.
	  See \code{\link{contingency}}.
	}
	\item{constancy}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Constancy table.
	  See \code{\link{constancy}}.
	}
	\item{average}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Mean cover of species in the plots where they occur.
	  See \code{\link{average}}.
	}
	\item{as.table}{
	  \code{signature(x = "VegsoupPartition")}:
	  Tabulate partitions against a variable of the sites data.
	  See \code{\link{as.table}}.
	}
%% 7
  \bold{ 7) Descriptive statistics and additional summaries }
	\item{quantile}{
	  \code{signature(x = "VegsoupPartition")}:
	  Sample quantiles for each species in each partition (cluster).
	  See \code{\link{quantile}}.
	}
	\item{richness}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Retrieve dataset, sample or species richness grouped by
	  partitions (clusters).
	  See \code{\link{richness}}.
	}
	\item{spread}{
	  \code{signature(obj = "VegsoupPartition")}:
	  List occurrences of species in partitions (clusters).
	  See \code{\link{spread}}.
	}
	\item{private}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Species that occur in a single partition only.
	  See \code{\link{private}}.
	}
	\item{shared}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Compute a matrix showing percentages of shared species between
	  partitions (clusters).
	  See \code{\link{shared}}.
	}
	\item{typical}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Identify samples (plots) that typify partitions based on dissimilarity.
	  See \code{\link{typical}}.
	}
	\item{partitioningMatrix}{
	  \code{signature(x = "VegsoupPartition")}:
	  Create a matrix of memberships of plots to partitions.
	  See \code{\link{partitioningMatrix}}.
	}
	\item{partitioningCombinations}{
	  \code{signature(x = "VegsoupPartition")}:
	  Tabulate all possible combinations of partitions.
	  See \code{\link{partitioningCombinations}}.
	}
%% 8
  \bold{ 8) Cluster validation }
	\item{disdiam}{
	  \code{signature(x = "VegsoupPartition")}:
	  Maximum within-cluster dissimilarity of all partitions.
	  See \code{\link{disdiam}}.
	}
	\item{silhouette}{
	  \code{signature(x = "VegsoupPartition")}:
	  Compute silhouette information.
	  See \code{\link{silhouette}}.
	}
	\item{partana}{
	  \code{signature(x = "VegsoupPartition")}:
	  Mean similarity of plots to partitions (clusters).
	  See \code{\link{partana}}.
	}
	\item{tabdev}{
	  \code{signature(x = "VegsoupPartition")}:
	  Validity assessment by table deviance.
	  See \code{\link{tabdev}}.
	}
	\item{stable}{
	  \code{signature(x = "VegsoupPartition")}:
	  Stability of the partitioning if it is repeated with random subsets.
	  See \code{\link{stable}}.
	}
%% 9
  \bold{ 9) Indicator species (fidelity) methods}
	\item{fidelity}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Calculate fidelity values and promote to class
	  \code{"VegsoupPartitionFidelity"}.
	  See \code{\link{fidelity}} and
	  \code{\linkS4class{VegsoupPartitionFidelity}}.
	}
	\item{SigFidelity}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Permutation test for the association of species and partitions.
	  See \code{\link{SigFidelity}}.
	}
	\item{FisherTest}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Fisher's exact test for the association of species and partitions.
	  See \code{\link{FisherTest}}.
	}
	\item{Phi}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Phi coefficient of association.
	  See \code{\link{Phi}}.
	}
	\item{Indval}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Indicator value by Dufrene and Legendre.
	  See \code{\link{Indval}}.
	}
	\item{differential}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Differential species.
	  See \code{\link{differential}}.
	}
	\item{tdv}{
	  \code{signature(x = "VegsoupPartition")}:
	  Total differential value.
	  See \code{\link{tdv}}.
	}
	\item{isamic}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Indicator species analysis to minimize intermediate constancy.
	  See \code{\link{isamic}}.
	}
	\item{murdoch}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Indicator species analysis by Murdoch's preference function.
	  See \code{\link{murdoch}}.
	}
%% 10
  \bold{ 10) Plot methods }
	\item{plot}{
	  \code{signature(x = "VegsoupPartition", y = "missing")}:
	  Ordination plot highlighting partitions.
	  See \code{\link{plot-methods}}.
	}
	\item{hist}{
	  \code{signature(x = "VegsoupPartition")}:
	  Histogram of the number of species in partitions.
	  See \code{\link{hist}}.
	}
	\item{rectangles}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Create a plot of matrix dimensions of each partition (cluster).
	  See \code{\link{rectangles}}.
	}
%% 11
  \bold{ 11) Typesetting and text output methods }
	\item{Latex}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Save a LaTeX file.
	  See \code{\link{Latex}}.
	}
	\item{write.verbatim}{
	  \code{signature(obj = "VegsoupPartition")}:
	  Output fixed column width table.
	  See \code{\link{write.verbatim}}.
	}
%% 12
  \bold{ 12) Spatial output methods }
	\item{KML}{
	  \code{signature(x = "VegsoupPartition")}:
	  Save a KML file for visualization in Google Earth.
	  See \code{\link{KML}}.
	}
%% 13
  \bold{ 13) Comparisons of two objects }
	\item{accuracy}{
	  \code{signature(obj1 = "VegsoupPartition", obj2 = "VegsoupPartition")}:
	  Accuracy statistics of two objects under comparison.
	  See \code{\link{accuracy}}.
	}
	\item{confusion}{
	  \code{signature(obj1 = "VegsoupPartition", obj2 = "VegsoupPartition")}:
	  Confusion matrix of two objects.
	  See \code{\link{confusion}}.
	}
  }
}

\author{ Roland Kaiser }

\seealso{
  \code{\link{VegsoupPartition}},
  \code{\linkS4class{Vegsoup}},
  \code{\linkS4class{VegsoupPartitionFidelity}}
}

\examples{
showClass("VegsoupPartition")

data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 4, method = "ward")
x

partitions(x)

# all methods for class 'Vegsoup' apply
dim(x)

# partitions are numbered consecutively if some of them are dropped
y <- x[partitioning(x) \%in\% c(2, 4), ]
partitions(y)

# return to an object without partitions
as(x, "Vegsoup")
}

\keyword{classes}

