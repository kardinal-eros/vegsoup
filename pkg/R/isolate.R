#if (!isGeneric("isolate")) {
setGeneric("isolate",
	function (x, ...)
		standardGeneric("isolate")
)
#}

setMethod("isolate",
	signature(x = "VegsoupPartition"),
	function (x, plot, ...) {
		if (!is.character(plot)) {
			stop("plot must be a character vector of plot names", call. = FALSE)
		}
		i <- match(plot, rownames(x))
		if (any(is.na(i))) {
			stop("plot identifier ", paste(plot[is.na(i)], collapse = ", "),
				" not found", call. = FALSE)
		}
		p <- sort(unique(x@part))
		l <- .renumberLabels(x)
		x@part[ i ] <- max(p) + 1
		if (length(l) > 0) {
			l <- make.unique(c(l, "isolated"))
			x@labels <- l[match(sort(unique(x@part)), c(p, max(p) + 1))]
		}
		#	a partition might have lost all its plots
		x@part[] <- match(x@part, sort(unique(x@part)))
		x@k <- length(unique(x@part))
	return(x)
	}
)		