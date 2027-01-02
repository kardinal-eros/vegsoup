setMethod("[",
	signature(x = "Vegsoup",
	i = "ANY", j = "ANY", drop = "missing"),
	function (x, i, j, ..., drop = TRUE) {
		#	names of plots and species
		ij <- list(rownames(x), if (missing(j)) NULL else colnames(x))

		#	check arguments
		index <- function (i, names) {
			if (any(is.na(i)))
				stop("NAs not allowed in indices", call. = FALSE)
			if (is.logical(i))
				stopifnot(length(i) == length(names))
			if (is.numeric(i) | is.logical(i)) return(names[i])
			if (is.character(i)) return(names[match(i, names)])
			stop("index must be one of numeric, logical or character")
		}
		i <- if (missing(i) || is.null(i)) ij[[1]] else index(i, ij[[1]])
		j <- if (missing(j) || is.null(j)) NULL else index(j, ij[[2]])

		#	rows of species data, in the order of plots requested,
		#	the order of species is not changed
		X <- species(x)
		ii <- which(X$plot %in% i)
		if (!is.null(j)) {
			ii <- ii[sprintf("%s@%s", X$abbr[ii], X$layer[ii]) %in% j]
		}
		ii <- if (anyDuplicated(i)) {
			unlist(lapply(i, function (i) ii[which(X$plot[ii] == i)]))
		} else {
			ii[order(match(X$plot[ii], i))]
		}
		if (length(ii) < 1) stop("empty subset!", call. = FALSE)
		X <- .subsetSpecies(X, ii)

		#	can not to be replaced with species<- because
		#	of a recursive call to "[" !
		x@species <- X

		#	subset remaining slots
		i <- unique(X$plot)
		
		###
		x@sites <- x@sites[match(i, rownames(sites(x))), ,drop = FALSE]
		x@taxonomy <- taxonomy(x)[taxonomy(x)$abbr %in% abbr(X), ]
		
		x@layers <- layers(x)[layers(x) %in% unique(X$layer)]
		if (length(x@group) != 0) x@group <- x@group[names(x@group) %in% i]
		x <- .setCombined(x, .combined(x))

		return(x)
	}
)

setMethod("[",
	signature(x = "VegsoupPartition",
	i = "ANY", j = "ANY", drop = "missing"),
	function (x, i, j, ..., drop = TRUE) {
		#	x <- prt; i = partitioning(prt) %in% c(1,10)
		part <- partitioning(x)
		
		if (missing(i)) i <- rep(TRUE, nrow(x))
		if (missing(j)) j <- rep(TRUE, ncol(x))
		
		tmp <- as(x, "Vegsoup")
		tmp <- tmp[i, j, ...]
		
		if (FALSE) {  # a little bit too verbose
			if (length(unique(part[names(part) %in% rownames(tmp)])) != getK(x)) {
				message(" Partitioning vector was subsetted!",
					" k was changed accordingly")
			}
		}
		
		#	develop class VegsoupPartition from class Vegsoup
		r <- new("VegsoupPartition", tmp)
		#	and reassign class slots
		r@part <- part[match(rownames(r), names(part))]
		r@labels <- .renumberLabels(x, match(sort(unique(r@part)), sort(unique(part))))
		k <- length(unique(r@part))
		r@part[] <- as.integer(as.character(factor(r@part, labels = 1:k)))
		r@partitioning.method = x@partitioning.method
		r@k = k
		r@group = r@group[match(rownames(r), names(part))]

		#	validity
		if (!identical(names(r@part), rownames(tmp))) {
			stop("inconsistency when subsetting partitioning vector")
		}
		return(r)
	}
)

#setReplaceMethod("[", c("Vegsoup", "ANY", "missing", "ANY"), 
#	function(x, i, j, value) {
#		if (!("sites" %in% slotNames(x)))
#			stop("no [[ method for object without slot sites")
#		x@sites[[i]] <- value
#		x
#	}
#)

#	indexing method
setMethod("$", "Vegsoup",
	function(x, name) {
		if (!("sites" %in% slotNames(x))) {
			stop("no $ method for object without slot sites")
		}
		return(sites(x)[[name]])
		#do.call("$", list = (sites(x), name))
	}
)

setReplaceMethod("$",
	signature(x = "Vegsoup"),
	function (x, name, value) {
		if (!("sites" %in% slotNames(x)))
			stop("no $<- method for object without attributes")
 		r <- sites(x)
		r[[name]] <- value
		x@sites <- .joinSites(r, .geometry(x))
		return(x)
	}
)