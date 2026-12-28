#	standardisation
#	vegan defines:
#	decostand(x, method, MARGIN, range.global, logbase = 2,
#	na.rm = FALSE, ...)

#if (!isGeneric("decostand")) {
setGeneric("decostand",
	function (x, method, MARGIN, range.global, logbase = 2, na.rm = FALSE, ...)
	standardGeneric("decostand"))
#}

#if (!isGeneric("decostand<-")) {
setGeneric("decostand<-",
	function (x, value)
		standardGeneric("decostand<-")
)
#}

setMethod("decostand",
		signature(x = "Vegsoup"),
			function (x) {
				slot(slot(x, "decostand"), "method")
			}
)

setReplaceMethod("decostand",
	signature(x = "Vegsoup", value = "character"),
	function (x, value) {
		#	taken from vegan
		METHODS <- c("total", "max", "frequency", "normalize", "range",
			"standardize", "pa", "chi.square", "hellinger", "log",
			"wisconsin", "cap") # cap is not defined in vegan
		value <- match.arg(value, METHODS, several.ok = TRUE)
		x@decostand <- new("decostand", method = value)
		return(x)
	}
)

#	recompute partitioning with the method of the object,
#	needed if standardization or dissimilarity changes
.recomputePartition <- function (x) {
	m <- x@partitioning.method
	if (m %in% c("ward", "flexible", "pam", "kmeans", "optpart",
		"wards", "fanny", "FCM", "KM")) {
		fidelity <- inherits(x, "VegsoupPartitionFidelity")
		if (m == "fanny") {
			#	memberships of the former partitioning
			x@sites <- x@sites[, !names(x@sites) %in% paste0("M", seq_len(getK(x)))]
		}
		x <- VegsoupPartition(x, k = getK(x), method = m)
		message("recomputed partitioning")
		if (fidelity) message("dropped fidelity values, they have to be calculated again")
	} else if (!m %in% c("", "external")) {
		#	a single cluster and external partitions depend neither on
		#	standardization nor on dissimilarity, but user supplied
		#	functions are not stored
		warning("partitioning was obtained by a function",
			" and is not recomputed", call. = FALSE)
	}
	return(x)
}

setReplaceMethod("decostand",
	signature(x = "VegsoupPartition", value = "character"),
	function (x, value) {
		#	taken from vegan
		METHODS <- c("total", "max", "frequency", "normalize", "range",
			"standardize", "pa", "chi.square", "hellinger", "log",
			"wisconsin", "cap") # cap is defined in vegan
		value <- match.arg(value, METHODS, several.ok = TRUE)

		if (!identical(value, decostand(x))) {
			x@decostand <- new("decostand", method = value)
			x <- .recomputePartition(x)
			#	individual based indices use standardized abundances
			if (inherits(x, "VegsoupPartitionFidelity") &&
				x@fidelity.method %in% c("r.ind", "r.ind.g", "s.ind", "s.ind.g", "TCR"))
				warning("fidelity values are not recalculated", call. = FALSE)
		}
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "Vegsoup", value = "NULL"),
 	function (x, value) {
		x@decostand <- new("decostand", method = NULL)
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "VegsoupPartition", value = "NULL"),
	function (x, value) {
		if (!is.null(decostand(x))) {	
			x@decostand <- new("decostand", method = NULL)
			x <- .recomputePartition(x)
		}
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "VegsoupPartitionFidelity", value = "NULL"),
	function (x, value) {
		if (!is.null(decostand(x))) {
			x@decostand <- new("decostand", method = NULL)
			#	do not recompute
			#	message("decostand set to NULL, but did not recompute partitioning")
		}
		return(x)
	}
)

#	cumulative abundance profile
#	De Caceres et al. 2013 Methods in Ecology and Evolution 4: 1167-1177
#	the value in a layer is the cover in this layer plus the cover in all layers above,
#	only layers where the species was observed get a value
#	layers(x) must be ordered from the lowest to the uppermost layer
cap <- function (x, asVegsoup = FALSE) {
	.checkLayerOrder(layers(x))
	X <- species(species(x))[, 1:4] #! get slot data
	v <- indices(x, "numeric")$x
	if (anyNA(v)) stop("cover scale codes do not match data", call. = FALSE)

	#	species in plots, running sums from the uppermost layer downwards
	i <- match(X$abbr, unique(X$abbr))
	g <- (match(X$plot, unique(X$plot)) - 1) * max(i, 0) + i
	g <- match(g, unique(g))
	s <- numeric(max(g, 0))
	for (l in rev(layers(x))) {
		i <- which(X$layer == l)
		s[g[i]] <- s[g[i]] + v[i]
		v[i] <- s[g[i]]
	}
	X$cov <- as.character(v)

	#	plots, species and layers are the same, no need to validate again
	r <- x@species
	r@data <- X
	if (asVegsoup) {
		x@species <- r
		x@coverscale <- Coverscale("as.is") # must change
		return(x)
	} else {
		return(r)
	}
}

#	the order of layers can only be tested for the usual names, e.g. tl1, tl2, sl, hl and ml
.checkLayerOrder <- function (x) {
	i <- match(sub("[0-9]*$", "", x), c("ml", "hl", "sl", "tl"))
	if (anyNA(i)) return(invisible(TRUE))
	#	tl1 is above tl2
	n <- as.integer(sub("^[a-z]*", "0", x))
	r <- !is.unsorted(order(order(i, -n)))
	if (!r) {
		warning("cumulative abundance profiles need layers ordered from the lowest",
			" to the uppermost, but layers(x) is ", paste(x, collapse = ", "),
			", use layers(x) <- c(", paste0("\"", x[order(i, -n)], "\"", collapse = ", "), ")",
			call. = FALSE)
	}
	return(invisible(r))
}
