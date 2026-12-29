#	number of partitions
setGeneric("getK",
	function (x)
		standardGeneric("getK")
)
setMethod("getK",
	signature(x = "VegsoupPartition"),
	function (x) {
		x@k
	}
)

#	retrieve partitions
if (!isGeneric("partitioning")) {
setGeneric("partitioning",
	function (x)
		standardGeneric("partitioning")
)
}

setMethod("partitioning",
	signature(x = "VegsoupPartition"),
	function (x) x@part
)

#	names of partitions, character(0) if there are none
#	objects created before version 0.3-24 do not have the slot
.partitionLabels <- function (x) {
	if (.hasSlot(x, "labels")) x@labels else character(0)
}

#	add the slot to objects of earlier versions
.addLabels <- function (x) {
	if (inherits(x, "VegsoupPartition") && !.hasSlot(x, "labels")) x@labels <- character(0)
	return(x)
}

#	names after renumbering, has to be called before slot part changes
#	i: for each new partition the position among the present ones
.renumberLabels <- function (x, i = seq_along(unique(x@part))) {
	l <- .partitionLabels(x)
	if (length(l) > 0) l <- l[sort(unique(x@part))][i]
	return(l)
}

setGeneric("partitionNames",
	function (x)
		standardGeneric("partitionNames")
)

setMethod("partitionNames",
	signature(x = "VegsoupPartition"),
	function (x) {
		i <- sort(unique(partitioning(x)))
		l <- .partitionLabels(x)
		if (length(l) > 0) l[i] else as.character(i)
	}
)

setGeneric("partitionNames<-",
	function (x, value)
		standardGeneric("partitionNames<-")
)

setReplaceMethod("partitionNames",
	signature(x = "VegsoupPartition", value = "character"),
	function (x, value) {
		i <- sort(unique(partitioning(x)))
		if (length(value) != length(i)) {
			stop("need a name for each of the ", length(i), " partitions", call. = FALSE)
		}
		if (anyNA(value) || any(value == "") || anyDuplicated(value)) {
			stop("names of partitions must be complete and unique", call. = FALSE)
		}
		l <- character(max(i))
		l[i] <- value
		x@labels <- l
		return(x)
	}
)

setReplaceMethod("partitionNames",
	signature(x = "VegsoupPartition", value = "NULL"),
	function (x, value) {
		x@labels <- character(0)
		return(x)
	}
)

#	replace partitions
if (!isGeneric("partitioning<-")) {
setGeneric("partitioning<-",
	function (x, value)
		standardGeneric("partitioning<-")
)
}

setReplaceMethod("partitioning",
	signature(x = "VegsoupPartition", value = "numeric"),
	function (x, value) {
		if (length(value) != length(partitioning(x))) {
			stop("replacement does not match in length", call. = FALSE)
		}
		if (is.null(names(value))) {
			names(value) <- rownames(x)
		}
		else {
			if (length(intersect(names(value), rownames(x))) != nrow(x)) {
				stop("if value has names, those have to match rownames(x)")
			}
			else {
				value <- value[match(rownames(x), names(value))]
			}
		}
		#	it is not known if numbers still have the same meaning
		if (length(.partitionLabels(x)) > 0 && any(value != partitioning(x))) {
			x@labels <- character(0)
			message("dropped names of partitions, use partitionNames(x) <- value to set them")
		}
		x@part <- value
		x@k <- length(unique(value))
		return(x)
	}
)

#	subset by partition
if (!isGeneric("partition")) {
setGeneric("partition",
	function (x, value, ...)
		standardGeneric("partition")
)
}

setMethod("partition",
	signature(x = "VegsoupPartition"),
	function (x, value) {
			if (is.logical(value)) {
				stopifnot(length(value) == getK(x))
				value <- which(value)
			}
			if (all(value < 0)) { # drop
				stopifnot(!any(abs(value) > getK(x)))
				i <- !partitioning(x) %in% abs(value)
			} else {
				stopifnot(!any(value > getK(x)))
				i <- partitioning(x) %in% value
			}
			x[ i, ]
	}
)

#	tabulate partition vector to matrix
if (!isGeneric("partitioningMatrix")) {
setGeneric("partitioningMatrix",
	function (x)
		standardGeneric("partitioningMatrix")
)
}

setMethod("partitioningMatrix",
	signature(x = "VegsoupPartition"),
	function (x) {
		res <- t(sapply(partitioning(x),
			function (y) {
				as.numeric(y == levels(factor(partitioning(x))))
			}))
		dimnames(res)[2] <- list(levels(factor(partitioning(x))))
	return(res)
	}
)

#	matrix of possible partition combinations
setGeneric("partitioningCombinations",
	function (x, collapse)
		standardGeneric("partitioningCombinations")
)

.partitioningCombinations <- function (x, collapse) {
	if (missing(collapse)) {
		collapse = "+"
	}	
	cluster <- levels(as.factor(partitioning(x)))
	cl.comb <- function (x) {
		k <- length(x) #getK(x)# 
		ep <- diag(1, k, k)
		names.ep <- x
		for (j in 2:k) {
			nco <- choose(k, j)
			co <- combn(k, j)
			epn <- matrix(0, ncol = nco, nrow = k)
			for (i in seq_len(ncol(co))) {
				epn[co[, i], i] <- 1
				names.ep <- c(names.ep, paste(x[co[,i]], collapse = collapse))
			}
		ep <- cbind(ep, epn)
		}
		colnames(ep) <- names.ep
		return(ep)
	}
	res <- cl.comb(cluster)
	return(res)
}

setMethod("partitioningCombinations",
	signature(x = "VegsoupPartition"),
	.partitioningCombinations
)

#	number of samples per cluster
if (!isGeneric("partitions")) {
setGeneric("partitions",
	function (x, ...)
		standardGeneric("partitions")
)
}

.partitions <- function (x) {
	r <- as.vector(table(partitioning(x)))
	names(r) <- seq_len(getK(x))
	return(r)
}

setMethod("partitions",
	signature(x = "VegsoupPartition"),
	.partitions
)