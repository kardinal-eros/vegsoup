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
		x@decostand <- new("decostand", method = value, trans = .vegtrans(x))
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

#	individual based indices use standardized abundances
.warnFidelity <- function (x) {
	if (inherits(x, "VegsoupPartitionFidelity") &&
		x@fidelity.method %in% c("r.ind", "r.ind.g", "s.ind", "s.ind.g", "TCR"))
		warning("fidelity values are not recalculated", call. = FALSE)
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
			x@decostand <- new("decostand", method = value, trans = .vegtrans(x))
			x <- .recomputePartition(x)
			.warnFidelity(x)
		}
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "Vegsoup", value = "NULL"),
 	function (x, value) {
		x@decostand <- new("decostand", method = NULL, trans = .vegtrans(x))
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "VegsoupPartition", value = "NULL"),
	function (x, value) {
		if (!is.null(decostand(x))) {	
			x@decostand <- new("decostand", method = NULL, trans = .vegtrans(x))
			x <- .recomputePartition(x)
		}
		return(x)
	}
)

setReplaceMethod("decostand",
	signature(x = "VegsoupPartitionFidelity", value = "NULL"),
	function (x, value) {
		if (!is.null(decostand(x))) {
			x@decostand <- new("decostand", method = NULL, trans = .vegtrans(x))
			#	do not recompute
			#	message("decostand set to NULL, but did not recompute partitioning")
		}
		return(x)
	}
)

#	cumulative abundance profile
#	De Caceres et al. 2013 Methods in Ecology and Evolution 4: 1167-1177
#	the value in a layer is the cover in this layer plus the cover in all layers above,
#	also in layers below the lowest one where the species was observed,
#	the result has therefore more species in layers than x
cap <- function (x, asVegsoup = FALSE) {
	X <- species(species(x))[, 1:4] #! get slot data
	v <- indices(x, "numeric")$x
	if (anyNA(v)) stop("cover scale codes do not match data", call. = FALSE)

	#	species in plots
	pl <- unique(X$plot)
	ab <- unique(X$abbr)
	g <- (match(X$plot, pl) - 1) * length(ab) + match(X$abbr, ab)
	ug <- sort(unique(g))
	g <- match(g, ug)

	#	running sums from the uppermost layer downwards
	s <- numeric(length(ug))
	seen <- logical(length(ug))
	r <- list()
	for (l in .orderLayers(layers(x))) {
		i <- which(X$layer == l)
		s[g[i]] <- s[g[i]] + v[i]
		seen[g[i]] <- TRUE
		r[[l]] <- data.frame(g = which(seen), layer = rep(l, sum(seen)), cov = s[seen])
	}
	r <- do.call("rbind", r)
	#	plots must be in order
	r <- r[order((ug[r$g] - 1) %/% length(ab)), ]
	i <- ug[r$g] - 1
	r <- data.frame(plot = pl[i %/% length(ab) + 1], abbr = ab[i %% length(ab) + 1],
		layer = r$layer, cov = as.character(r$cov), stringsAsFactors = FALSE)

	#	no need to validate again
	res <- x@species
	res@data <- r
	if (asVegsoup) {
		x@species <- res
		x@coverscale <- Coverscale("as.is") # must change
		return(x)
	} else {
		return(res)
	}
}

#	standardized species matrix with the columns of x,
#	method "cap" adds species in layers where they were not observed
.asNumericObserved <- function (x) {
	as.numeric(x)[, colnames(x), drop = FALSE]
}
