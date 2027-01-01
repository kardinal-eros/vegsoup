#	diagnostic values are computed by functions in fidelity-measures.R

#	compute fidelity measure for all species, returns matrix of species by clusters
#	X: plots in rows
.fidelityStat <- function (X, cluster, method, group, c, alternative, w = NULL) {
	Np <- if (is.null(w)) table(cluster) else rowsum(w, cluster)
	r <- .fidelityMethod(.sumPartitions(X, cluster, w), Np, method, c, alternative)
	if (!is.null(group)) r <- r[, group, drop = FALSE]
	return(r)
}

#	perform bootstrap of diagnostic values, returns lower and upper confidence limits
.fidelityBootstrap <- function (X, cluster, method, group, c, alternative, nboot, alpha, verbose) {
	nsps <- ncol(X)
	nsts <- nrow(X)
	ngps <- if (is.null(group)) nlevels(cluster) else 1
	
	cat("perform bootstrap")
	if (verbose) {
		pb <- txtProgressBar(min = 0, max = nboot,
		char = '.', width = 45, style = 3)
	}		
	dmb <- array(0, dim = c(nboot, nsps, ngps))
	dmlower <- matrix(0, nsps, ngps)
	dmupper <- matrix(0, nsps, ngps)
	
	for (b in seq_len(nboot)) {
		if (verbose) setTxtProgressBar(pb, b)
		#	number of times each plot is drawn
		w <- tabulate(sample(nsts, replace = TRUE), nsts)
		dmb[b, , ] <- .fidelityStat(X, cluster, method, group, c, alternative, w)
	}

	for (i in seq_len(nsps)) {	
		for (k in seq_len(ngps)) {	
			sdmb <- sort(dmb[,i,k])
			dmlower[i, k] <- sdmb[max(1, (alpha / 2.0) * nboot)]
			dmupper[i, k] <- sdmb[(1 - (alpha / 2.0)) * nboot]
		}
	}
	if (verbose) close (pb)
	dmlower <- data.frame(dmlower)
	dmupper <- data.frame(dmupper)
	row.names(dmlower) <- names(X)

	if (is.null(group))
		names(dmlower) <- levels(cluster)
	else
		names(dmlower) <- group
	
	row.names(dmupper) <- names(X)
	if (is.null(group)) {
		names(dmupper) <- levels(cluster)
	}
	else {
		names(dmupper) <- group
	}
	
	return(list(lower = dmlower, upper = dmupper))
}

#	to do: add column for indicator value, high priority!
".fidelityVegsoupPartition" <- function (obj, method = "r.g", group = NULL, nboot = 0, alpha = 0.05, c = 1, alternative = "greater", fast = FALSE, verbose = TRUE, ...) {

	#	OptimClass (Tichy et al. 2010)
	#	tests the right-tailed hypothesis (alternative = "greater") of a Fisher test
	
	#	argument fast is no longer used

	if (getK(obj) < 2) {
		if (verbose)
			cat("results maybe meaningless with k = ", getK(obj))
	}
	
	if (method %in% c("r.ind", "r.ind.g", "s.ind", "s.ind.g", "TCR")) {
		if (method == "TCR" && !(is.null(decostand(obj)) && is.null(vegtrans(obj)))) {
			message("TCR is not defined for standardized or transformed data!",
				"\nset decostand(obj) <- NULL and vegtrans(obj) <- NULL")
			#	dont recompute partitioning
			obj <- .rawCover(obj)
		}
		if (verbose) cat("individual based index")
		r.ind <- TRUE #	Fisher test needs binary matrix
		X <- .asNumericObserved(obj)
	}
	else {
		if (verbose) cat("presence/absence based index\n")
		X <- as.logical(obj)
		r.ind <- FALSE # Fisher can use matrix X
	}

	alternative <- match.arg(as.character(alternative), c("greater", "less", "two.sided"))
	cluster <- as.factor(partitioning(obj))
	
	if (!is.null(group)) {
		if (group > getK(obj)) stop("group must be within getK(obj)")
	}
	
	if (sum(is.na(cluster)) > 0) stop("Cannot deal with NA values. Please Remove and run again.")
	if (sum(is.na(X)) > 0) stop("Cannot deal with NA values. Please Remove and run again.")
	
	#	compute fidelity measure
	#	system.time() calls gc(), which takes much longer than the computation
	start <- proc.time()[[3]]
	dm <- .fidelityStat(X, cluster, method, group, c, alternative)
	#	not defined, e.g. for species present in all plots
	dm[is.na(dm)] <- 0
	#	IndVal.g returns the square root of indval (package(labdsv))!
	if (method == "IndVal.g") dm <- dm ^ 2
	time.dm <- proc.time()[[3]] - start
	
	#	compute Fisher test
	
	#	get binary matrix if fidelity measure is based on abundances
	if (r.ind) X <- as.logical(obj)
	
	start <- proc.time()[[3]]
	ft <- .fidelityStat(X, cluster, "Fisher", group, c, alternative)
	time.ft <- proc.time()[[3]] - start
	
	if (verbose) {
		message("computed fidelity measure ", method, " in ",
			round(time.dm, 3), " sec", appendLF = FALSE)
		message(" and Fisher test in ",
			round(time.ft, 3), " sec")
	}
	
	#	perform bootstrap of diagnostic values
	if (nboot > 0) {
		ci <- .fidelityBootstrap(X, cluster, method, group, c, alternative, nboot, alpha, verbose)
	}
	else {
		ci <- matrix(NA, nrow = nrow(dm), ncol = ncol(dm))
		ci <- list(lower = ci, upper = ci)
	}

	#	develop class VegsoupPartitionFidelity from class VegsoupPartition
	r <- new("VegsoupPartitionFidelity", .addLabels(obj))
	#	assign class slots
	r@stat <- as.matrix(dm)
	r@fisher.test <- as.matrix(ft)
	r@lowerCI <- as.matrix(ci$lower)
	r@upperCI <- as.matrix(ci$upper)
	r@nboot <- as.integer(nboot)
	r@fidelity.method <- method

	return(invisible(r))
}

setGeneric("fidelity",
	function (obj, method = "r.g", group = NULL, nboot = 0, alpha = 0.05, c = 1, alternative = "greater", fast = FALSE, verbose = TRUE, ...)
	standardGeneric("fidelity")
)
setMethod("fidelity",
	signature(obj = "VegsoupPartition"),
	.fidelityVegsoupPartition
)

#	get methods
setGeneric("getStat",
	function (obj, ...)
		standardGeneric("getStat")
)
setMethod("getStat",
	signature(obj = "VegsoupPartitionFidelity"),
	function (obj) obj@stat	
)	
