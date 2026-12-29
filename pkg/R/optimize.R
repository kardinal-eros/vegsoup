#	optimise partitioning using Dave Roberts OPSTIL procedure
if (!isGeneric("optsil")) {
setGeneric("optsil",
	function (x, maxitr = 100, verbose = FALSE, ...)
		standardGeneric("optsil")
) }

setMethod("optsil",
	signature(x = "VegsoupPartition"),
	function (x, maxitr = 100, verbose = FALSE, ...) {
		k <- getK(x)
		if (k == 1) stop("meaningless with k = ", k)
		
		n <- names(x@part) # save names
		cl <- match.call() # catch call, not used at the moment
		
		if (any(names(cl) == "mode")) {
			if (cl$mode == "R") {
				stop("\n method not defined for R mode", call. = FALSE)
			}
		}
		
		cpu.time <- system.time( {
			r <- .optsil(
					x = partitioning(x), dist = as.dist(x), #, ...
					maxitr = maxitr)
			i <- r$numitr # iterations
		}, gcFirst = FALSE)
		
		#	modify object
		x@labels <- .renumberLabels(x, r$kept)
		x@part <- as.integer(r$clustering)
		names(x@part) <- n
		
		#	test if we have to change slot k
		kk <- length(unique(partitioning(x)))
		if (k != kk) {
			x@k <- kk
			#	good language
			message(ifelse(k > kk, "decreased ", "increased "),
				"number of partitions from ", k, " to ", kk)
		}
		
		if (verbose) {
			cat("\n time to optimise species matrix of", ncell(x), "cells",
				"and", k, "partitions:",
				cpu.time[3], "sec")
			cat("\n number of iterations performed:", i)
		}
		return(x)
	}
)

#	optimise partitioning using Dave Roberts OPTINDVAL procedure
if (!isGeneric("optindval")) {
setGeneric("optindval",
	function (x, maxitr = 100, minsiz = 5, verbose = FALSE, ...)
		standardGeneric("optindval")
) }
setMethod("optindval",
	signature(x = "VegsoupPartition"),
	function (x, maxitr = 100, minsiz = 5, verbose = FALSE, ...) {
		k <- getK(x)
		if (k == 1) stop("meaningless with k = ", k)
		
		n <- names(x@part) # save names
		cl <- match.call() # catch call, not used at the moment
		
		if (any(names(cl) == "mode")) {
			if (cl$mode == "R") {
				stop("\n method not defined for R mode", call. = FALSE)
			}
		}
		
		cpu.time <- system.time( {
			r <- .optindval(
					as.matrix(x, ...), partitioning(x),
					maxitr = maxitr,
					minsiz = minsiz)
			i <- r$numitr # iterations
		}, gcFirst = FALSE)
		
		#	modify object
		x@labels <- .renumberLabels(x)
		x@part <- as.integer(r$clustering)
		names(x@part) <- n
		
		#	test if we have to change slot k
		kk <- length(unique(partitioning(x)))
		if (k != kk) {
			x@k <- kk
			#	good language
			message(ifelse(k > kk, "decreased ", "increased "),
				"number of partitions from ", k, " to ", kk)
		}
		
		if (verbose) {
			cat("\n time to optimise species matrix of", ncell(x), "cells",
				"and", k, "partitions:",
				cpu.time[3], "sec")
			cat("\n number of iterations performed:", i)
		}
		return(x)
	}
)

#	optimise partitioning by the Total Differential Value of Monteiro-Henriques (2025)
setGeneric("opttdv",
	function (x, maxitr = 100, minsiz = 5, verbose = FALSE, ...)
		standardGeneric("opttdv")
)

setMethod("opttdv",
	signature(x = "VegsoupPartition"),
	function (x, maxitr = 100, minsiz = 5, verbose = FALSE, ...) {
		k <- getK(x)
		if (k == 1) stop("meaningless with k = ", k)
		#	partitions must not become empty
		if (minsiz < 1) stop("minsiz must be at least 1")

		n <- names(x@part) # save names
		m <- as.logical(x)
		p <- as.integer(.clustify(partitioning(x)))

		cpu.time <- system.time( {
			r <- .opttdv(m, p, maxitr = maxitr, minsiz = minsiz)
		}, gcFirst = FALSE)

		#	modify object
		x@labels <- .renumberLabels(x)
		x@part <- r$clustering
		names(x@part) <- n

		if (verbose) {
			cat("\n time to optimise species matrix of", ncell(x), "cells",
				"and", k, "partitions:",
				cpu.time[3], "sec")
			cat("\n number of iterations performed:", r$numitr)
			cat("\n total differential value:", mean(.tdv(m, p)), "before and",
				r$tdv, "after optimisation\n")
		}
		return(x)
	}
)

#	optimise partitioning by leave-one-out prediction of species lists
#	x: presence/absence matrix, plots in rows
#	p: integer vector of partitions, 1 to k
.optpred <- function (x, p, maxitr = 100) {
	k <- max(p)
	r <- .Fortran(F_optpred,
			pa = as.integer(t(x)), # species in rows
			numplt = nrow(x),
			numspc = ncol(x),
			clustering = as.integer(p),
			numcls = as.integer(k),
			maxitr = as.integer(maxitr),
			numitr = 0L,
			start = 0,
			score = 0,
			shrink = 0,
			cnt = integer(k * ncol(x)),
			clssiz = integer(k),
			spctot = integer(ncol(x)),
			clsscr = double(k))
	return(r[c("clustering", "start", "score", "shrink", "numitr")])
}

setGeneric("optpred",
	function (x, maxitr = 100, verbose = FALSE, ...)
		standardGeneric("optpred")
)

setMethod("optpred",
	signature(x = "VegsoupPartition"),
	function (x, maxitr = 100, verbose = FALSE, ...) {
		k <- getK(x)
		if (k == 1) stop("meaningless with k = ", k)

		n <- names(x@part) # save names
		m <- as.logical(x)
		p <- as.integer(.clustify(partitioning(x)))

		cpu.time <- system.time( {
			r <- .optpred(m, p, maxitr = maxitr)
		}, gcFirst = FALSE)

		#	modify object
		x@labels <- .renumberLabels(x, sort(unique(r$clustering)))
		x@part <- as.integer(factor(r$clustering))
		names(x@part) <- n

		#	test if we have to change slot k
		kk <- length(unique(partitioning(x)))
		if (k != kk) {
			x@k <- kk
			message("decreased number of partitions from ", k, " to ", kk)
		}

		if (verbose) {
			cat("\n time to optimise species matrix of", ncell(x), "cells",
				"and", k, "partitions:",
				cpu.time[3], "sec")
			cat("\n number of iterations performed:", r$numitr)
			cat("\n log-likelihood of plots left out:", r$start, "before and",
				r$score, "after optimisation\n")
		}
		return(x)
	}
)

#	optimise partitioning using Attila Lengyel's REMOS method
#	Lengyel, A., Roberts, D.W., Botta-Dukát, Z. Comparison of silhouette-based
#	reallocation methods for vegetation classification. Journal of Vegetation
#	Science. The R code of Appendix S1 is used as reference in tests/remos.R
.remos <- function (dist, x, lim = -0.001, method = 2, maxitr = Inf) {
	method <- as.integer(match.arg(as.character(method), c("1", "2")))
	if (!inherits(dist, "dist")) stop("dist must be an object of class dist")
	if (anyNA(dist)) stop("dist must not contain missing values")
	if (maxitr < 1) stop("maxitr must be at least 1")

	x <- as.integer(.clustify(x))
	n <- length(x)
	k <- max(x)
	if (attr(dist, "Size") != n) stop("dist and partitions do not match")

	r <- .Fortran(F_remos,
			dis = as.double(as.matrix(dist)),
			clustering = x,
			numplt = n,
			numclu = k,
			lim = as.double(lim),
			method = method,
			maxitr = as.integer(min(maxitr, .Machine$integer.max)),
			numitr = 0L,
			bstitr = 0L, # iteration of the partition returned
			numneg = 0L, # number of negative silhouette widths
			sumneg = 0, # and their absolute sum
			sumdis = double(k * n),
			clssiz = integer(k),
			width = double(n),
			neighb = integer(n),
			curid = integer(n),
			oldid = integer(n))
	return(r[c("clustering", "numitr", "bstitr", "numneg", "sumneg")])
}

if (!isGeneric("remos")) {
setGeneric("remos",
	function (x, lim = -0.001, method = 2, maxitr = Inf, verbose = FALSE, ...)
		standardGeneric("remos")
) }

setMethod("remos",
	signature(x = "VegsoupPartition"),
	function (x, lim = -0.001, method = 2, maxitr = Inf, verbose = FALSE, ...) {
		k <- getK(x)
		if (k == 1) stop("meaningless with k = ", k)
		
		n <- names(x@part) # save names
		cpu.time <- system.time( {
			r <- .remos(
					as.dist(x), partitioning(x),
					lim = lim,
					method = method,
					maxitr = maxitr)
		}, gcFirst = FALSE)
		
		#	modify object
		x@labels <- .renumberLabels(x, sort(unique(r$clustering)))
		x@part <- as.integer(factor(r$clustering))
		names(x@part) <- n
		
		#	test if we have to change slot k
		kk <- length(unique(partitioning(x)))
		if (k != kk) {
			x@k <- kk
			message("decreased number of partitions from ", k, " to ", kk)
		}
		
		if (verbose) {
			cat("\n time to optimise species matrix of", ncell(x), "cells",
				"and", k, "partitions:",
				cpu.time[3], "sec")
			cat("\n number of iterations performed:", r$numitr)
			cat("\n negative silhouette widths:", r$numneg, "\n")
		}
		return(x)
	}
)
