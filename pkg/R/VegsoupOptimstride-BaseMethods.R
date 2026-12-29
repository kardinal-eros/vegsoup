setMethod("getK",
	signature(x = "VegsoupOptimstride"),
	function (x) {
		x@optimstride$settings$args$k
	}	
)

setGeneric("method",
	function (x, ...)
		standardGeneric("method")
)

setMethod("method",
	signature(x = "VegsoupOptimstride"),
	function (x, ...) {
		x@optimstride$settings$args$method
})

setGeneric("stride",
	function (x, method, ...)
		standardGeneric("stride")
)

setMethod("stride",
	signature(x = "VegsoupOptimstride"),
	function (x, method, ...) {
		if (missing(method)) {
			method <- vegsoup::method(x)#[1]
		}	
		r <- x@optimstride$indicators
		m <- match(method, names(r))
		if (any(is.na(m))) stop("method ", paste(method[is.na(m)], collapse = ", "), " not found")
		return(r[m])
}) 

#	S3 method consistency
#stride.Vegsoup <- 
#	function (x, method, ...) stride(x, ...) # as(x, "matrix")
#	
#stride <- function (VegsoupOptimstride, ...) {
#	UseMethod("stride")
#}	
	
setGeneric("threshold",
	function (x, ...)
		standardGeneric("threshold")
)


setMethod("threshold",
	signature(x = "VegsoupOptimstride"),
	function (x, ...) {
		x@optimstride$settings$args$ft.threshold
	}
)

#	partitions of all methods, a list of matrices with numbers of partitions in columns
#	not available if the object was created before version 0.3-26
.stridePartitionings <- function (x) {
	os <- x@optimstride
	if (is.null(os$partitionings)) {
		stop("object does not contain partitions, please run OptimStride() again", call. = FALSE)
	}
	if (!identical(rownames(os$partitionings[[1]]), rownames(x)) || os$settings$ncol != ncol(x)) {
		stop("plots or species have changed, please run OptimStride() again", call. = FALSE)
	}
	return(os$partitionings)
}

#	number of faithful species in partitions
#	pa: presence/absence, plots in rows
#	p: partitioning vector, NA for plots that were dropped
#	returns a list with an element for each threshold
.faithful <- function (pa, p, ft.threshold, alternative) {
	if (anyNA(p)) {
		pa <- pa[!is.na(p), , drop = FALSE]
		p <- p[!is.na(p)]
	}
	n_pi <- t(rowsum(pa, p))
	r <- .fisherPval(n_pi, colSums(pa), table(p), length(p), alternative)
	lapply(ft.threshold, function (y) colSums(r < y))
}

#	returns a list of indicators for each threshold
.strideIndicators <- function (x, ft.threshold, alternative, partitionings = .stridePartitionings(x)) {
	pa <- as.logical(x)
	storage.mode(pa) <- "double"
	r <- lapply(partitionings, function (P) {
		r <- lapply(seq_len(ncol(P))[-1], function (k) .faithful(pa, P[, k], ft.threshold, alternative))
		lapply(seq_along(ft.threshold), function (i) {
			r <- c(list(c("1" = 0)), lapply(r, "[[", i))
			names(r) <- seq_along(r)
			r
		})
	})
	lapply(seq_along(ft.threshold), function (i) lapply(r, "[[", i))
}

.checkFtThreshold <- function (x, single = TRUE) {
	if (!is.numeric(x) || length(x) < 1 || anyNA(x) || any(x <= 0 | x > 1) || (single && length(x) > 1)) {
		stop("threshold of the Fisher test must be ", ifelse(single, "a single number", "numeric"),
			" greater than 0 and not above 1", call. = FALSE)
	}
}

#	indicators for the threshold of the object or another one
.indicators <- function (x, ft.threshold) {
	if (is.null(ft.threshold) || identical(ft.threshold, vegsoup::threshold(x))) {
		return(x@optimstride$indicators)
	}
	.checkFtThreshold(ft.threshold)
	.strideIndicators(x, ft.threshold, x@optimstride$settings$args$alternative)[[1]]
}

setGeneric("threshold<-",
	function (x, value)
		standardGeneric("threshold<-")
)

setReplaceMethod("threshold",
	signature(x = "VegsoupOptimstride", value = "numeric"),
	function (x, value) {
		x@optimstride$indicators <- .indicators(x, value)
		x@optimstride$settings$args$ft.threshold <- value
		return(x)
	}
)

setGeneric("optimclass1",
	function (x, ...)
		standardGeneric("optimclass1")
)

setMethod("optimclass1",
	signature(x = "VegsoupOptimstride"),
	function (x, ft.threshold = NULL, ...) {
		i <- .indicators(x, ft.threshold)
		t(sapply(i, function (x) sapply(x, sum)))
	}
)

setGeneric("optimclass2",
	function (x, threshold = 2, ...)
		standardGeneric("optimclass2")
)

setMethod("optimclass2",
	signature(x = "VegsoupOptimstride"),
	function (x, threshold = 2, ft.threshold = NULL, ...) {
		i <- .indicators(x, ft.threshold)
		t(sapply(i, function (x) sapply(x, function (x) length(which(x >= threshold)))))
	}
)

setGeneric("which.max")

#	from base
setMethod("which.max",
	signature(x = "VegsoupOptimstride"),
	function (x) {
		r <- sapply(stride(x), function (y) sapply(y, sum))
		r <- apply(r, 2, which.max)
		
		return(r)
	}
)

#	local maxima, for ties the largest number of partitions
.peaks <- function (x) {
	.turnpoints <- function (x) {
		r <- rle(as.vector(x))
		n <- length(r$values)
		if (n < 3) return(integer(0))
		d <- diff(r$values)
		cumsum(r$lengths)[which(d[-(n - 1)] > 0 & d[-1] < 0) + 1]
	}
	oc1 <- optimclass1(x)
	r <- lapply(seq_len(nrow(oc1)), function (i) .turnpoints(oc1[i, ]))
	names(r) <- rownames(oc1)
	return(r)
}

setGeneric("peaks",
	function (x, ...)
		standardGeneric("peaks")
)

setMethod("peaks",
	signature(x = "VegsoupOptimstride"),
	function (x, ...) {
		.peaks(x)
	}
)

#	generating function
#setMethod("print",
#	signature(object = "VegsoupOptimstride"),
#	function (object) {
#			print(object@optimstride)
#	}
#)

#if (!isGeneric("plot")) {
#	setGeneric("plot", function(x, y, ...)
#		standardGeneric("plot"))
#}	