#	transformation of cover values, complements decostand(x)
#	steps are stored in slot 'trans' of class "decostand" and are applied to the
#	values of observed species only, after "cap" and before any other standardization

#	objects saved with versions prior to 0.3-28 don't have the slot
.vegtrans <- function (x) {
	d <- x@decostand
	if (.hasSlot(d, "trans")) d@trans else character(0)
}

#	exponent of a step, NA for "log1p"
.vegtransPower <- function (x) {
	if (x == "log1p") return(NA_real_)
	if (x == "sqrt") return(0.5)
	p <- if (startsWith(x, "^")) suppressWarnings(as.numeric(substring(x, 2))) else NA
	if (is.na(p) || !is.finite(p) || p < 0) {
		stop("transformation must be \"sqrt\", \"log1p\" or a power, e.g. \"^0.25\",",
			" the exponent must not be negative", call. = FALSE)
	}
	return(p)
}

#	check steps, successive powers are a single power
.vegtransSteps <- function (x) {
	p <- vapply(x, .vegtransPower, 1, USE.NAMES = FALSE)
	r <- numeric(0)
	for (i in p) {
		n <- length(r)
		if (n > 0 && !is.na(i) && !is.na(r[n])) r[n] <- r[n] * i else r <- c(r, i)
	}
	r <- r[is.na(r) | r != 1]
	#	ifelse() returns a logical if there are no steps
	return(as.character(ifelse(is.na(r), "log1p", ifelse(r == 0.5, "sqrt", paste0("^", r)))))
}

#	absent species remain absent, also for exponent 0
.transform <- function (m, trans) {
	i <- which(m > 0)
	for (p in vapply(trans, .vegtransPower, 1)) {
		m[i] <- if (is.na(p)) base::log1p(m[i]) else m[i]^p
	}
	return(m)
}

#	remove standardization and transformation, partitions are not recomputed
.rawCover <- function (x) {
	x@decostand <- new("decostand", method = NULL)
	return(x)
}

setGeneric("vegtrans",
	function (x)
		standardGeneric("vegtrans")
)

setGeneric("vegtrans<-",
	function (x, value)
		standardGeneric("vegtrans<-")
)

setMethod("vegtrans",
	signature(x = "Vegsoup"),
	function (x) {
		r <- .vegtrans(x)
		if (length(r) == 0) NULL else r
	}
)

setReplaceMethod("vegtrans",
	signature(x = "Vegsoup", value = "character"),
	function (x, value) {
		x@decostand <- new("decostand", method = decostand(x),
			trans = .vegtransSteps(value))
		return(x)
	}
)

setReplaceMethod("vegtrans",
	signature(x = "VegsoupPartition", value = "character"),
	function (x, value) {
		value <- .vegtransSteps(value)
		if (!identical(value, .vegtrans(x))) {
			x@decostand <- new("decostand", method = decostand(x), trans = value)
			x <- .recomputePartition(x)
			.warnFidelity(x)
		}
		return(x)
	}
)

setReplaceMethod("vegtrans",
	signature(x = "Vegsoup", value = "NULL"),
	function (x, value) {
		vegtrans(x) <- character(0)
		return(x)
	}
)

#	only functions that are meaningful for covers, not the whole group "Math"
setMethod("sqrt",
	signature(x = "Vegsoup"),
	function (x) {
		vegtrans(x) <- c(vegtrans(x), "sqrt")
		return(x)
	}
)

setMethod("log1p",
	signature(x = "Vegsoup"),
	function (x) {
		vegtrans(x) <- c(vegtrans(x), "log1p")
		return(x)
	}
)

setMethod("^",
	signature(e1 = "Vegsoup", e2 = "numeric"),
	function (e1, e2) {
		if (length(e2) != 1) stop("the exponent must be a single number", call. = FALSE)
		vegtrans(e1) <- c(vegtrans(e1), paste0("^", e2))
		return(e1)
	}
)
