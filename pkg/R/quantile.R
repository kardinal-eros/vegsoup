#	summary statistics
#	replaces fivenum (Tukey Five-Number Summary)
#if (!isGeneric("quantile")) {
setGeneric("quantile",
	function (x, ...)
		standardGeneric("quantile")
)
#}
.quantile.Vegsoup <- function (x, probs = seq(0, 1, 0.25), na.rm = FALSE, names = TRUE, type = 7, coverscale = FALSE, ...) {
	if (coverscale & !(is.null(decostand(x)) & is.null(vegtrans(x)))) {
		message("disregard decostand method and transformation for calculations of quantiles")
		#	don't recompute partitioning
		x <- .rawCover(x)
	}
	if (!inherits(x, "VegsoupPartition")) {
		#	to keep the function below unchanged
		x <- VegsoupPartition(x, clustering = rep(1, nrow(x)))
	}
	xx <- .asNumericObserved(x)
	xx[ xx == 0 ] <- NA
	part <- sort(unique(partitioning(x)))
	#	only species that are present in a partition have quantiles
	ij <- which(!is.na(xx))
	tmp <- split(xx[ ij ],
		(match(partitioning(x), part)[ row(xx)[ ij ] ] - 1) * ncol(xx) + col(xx)[ ij ])
	res <- array(NA_real_, dim = c(ncol(xx), length(part), length(probs)),
		dimnames = list(colnames(xx), part, probs))
	i <- as.integer(names(tmp))
	tmp <- vapply(tmp, function (x) {
		stats::quantile(x, probs = probs, type = type, names = FALSE)
	}, numeric(length(probs)))
	tmp <- matrix(tmp, nrow = length(probs))
	for (j in seq(along = probs)) {
		res[ i + (j - 1) * ncol(xx) * length(part) ] <- tmp[ j, ]
	}
	#	groome names
	dimnames(res)[[3]] <- paste0("q", dimnames(res)[[3]])
	if (coverscale & is.ordinal(x)) {
		#	message("backconvert to coverscale: ", coverscale(x)@name)
		for (i in seq_len(dim(res)[3])) {
			tmp <- res[, , i]
			if (mode(tmp) != "numeric") mode(tmp) <- "numeric"
			vals <- as.character(cut(tmp,
				breaks = c(-1, coverscale(x)@lims, 100),
				labels = c(".", coverscale(x)@codes), right = FALSE))
			tmp.i <- tmp
			mode(tmp.i) <- "character"
			tmp.i[] <- vals
			res[, , i] <- tmp.i
		}
	} else {
			#	message("did not backconvert to coverscale: ", coverscale(x)@name)	
		if (coverscale & is.continuous(x)) {
			message("coverscale is not ordinal")
		}
	}
	res
}

setMethod("quantile",
	signature(x = "VegsoupPartition"),
	function (x, probs = seq(0, 1, 0.25), na.rm = FALSE, names = TRUE, type = 7, coverscale = FALSE, ...) {
		.quantile.Vegsoup(x, probs = probs, na.rm = na.rm, names = names, type = type, coverscale = coverscale, ...)	
	}
)

setMethod("quantile",
	signature(x = "Vegsoup"),
	function (x, probs = seq(0, 1, 0.25), na.rm = FALSE, names = TRUE, type = 7, coverscale = FALSE, ...) {
		.quantile.Vegsoup(x, probs = probs, na.rm = na.rm, names = names, type = type, coverscale = coverscale, ...)	
	}
)