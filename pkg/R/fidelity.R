#	diagnostic values are computed by functions in fidelity-measures.R

#	compute fidelity measure for all species, returns matrix of species by clusters
.fidelityStat <- function (X, cluster, method, group, c, alternative, fast, verbose) {
	if (verbose) {
		pbapply::pboptions(char = ".")
	}	
	if (fast) {
		dm <- mclapply(as.data.frame(X),
			function (x, ...) .fidelityMethod(
			x, cluster, method, group, c, ...))
		dm <- matrix(unlist(dm), ncol = nlevels(cluster), nrow = length(dm),
			dimnames = list(names(dm), levels(cluster)), byrow = TRUE)
	}
	else {
		if (verbose) {
		dm <- t(pbapply(X, 2,
			function (x, ...) .fidelityMethod(
			x, cluster, method, group, c, alternative = alternative, ...)))
		}
		else {
			dm <- t(apply(X, 2,
				function (x, ...) .fidelityMethod(
					x, cluster, method, group, c, alternative = alternative, ...)))
		}
	}

	if (is.null(group)) {
		colnames(dm) <- levels(cluster)
	} else {
		dm <- t(dm)
		colnames(dm) <- group
	}

	#	warning! should not happen
	dm[is.na(dm)] <- 0

	#	Latex method needs rownames for indexing
	#	all.equal(rownames(dm), names(obj))

	#	IndVal.g returns the square root of indval (package(labdsv))!
	if (method == "IndVal.g") {
		dm <- dm ^ 2
	}
	
	return(dm)
}

#	compute Fisher test for all species, returns matrix of species by clusters
.fidelityFisher <- function (X, cluster, group, alternative, fast, verbose) {
	if (verbose) {
		pbapply::pboptions(char = ".")
	}	
	if (fast) {
		ft <- mclapply(as.data.frame(X),
			function (x, ...) .fidelityMethod(
			x, cluster, "Fisher", group, alternative = alternative))
		ft <- matrix(unlist(ft), ncol = nlevels(cluster), nrow = length(ft),
			dimnames = list(names(ft), levels(cluster)), byrow = TRUE)
	}
	else {
		ft <- t(pbapply::pbapply(X, 2,
			function (x, ...) .fidelityMethod(
			x, cluster, "Fisher", group, alternative = alternative)))
	}
	
	if (is.null(group)) {
		colnames(ft) <- levels(cluster)
	} else {
		ft <- t(ft)
		colnames(ft) <- group
	}
	
	return(ft)
}

#	perform bootstrap of diagnostic values, returns lower and upper confidence limits
.fidelityBootstrap <- function (X, cluster, method, group, c, nboot, alpha, verbose) {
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
		bi <- sample(nsts, replace = TRUE)
		clusterb <- cluster[bi]
		for (i in seq_len(nsps)) {
			savb <- X[bi, i]
			dmb[b, i, ] <- .fidelityMethod(savb, clusterb, method, group, c)
		}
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
	
	#	gmv: group membership vector (clusters)
	#	sav: species abundance vector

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

	cluster <- as.factor(partitioning(obj))
	
	if (!is.null(group)) {
		if (group > getK(obj)) stop("group must be within getK(obj)")
	}
	
	if (sum(is.na(cluster)) > 0) stop("Cannot deal with NA values. Please Remove and run again.")
	if (sum(is.na(X)) > 0) stop("Cannot deal with NA values. Please Remove and run again.")
	
	#	init multicore if active
	if (fast) {
		message("fork multicore process on ", parallel::detectCores(), " cores")
	}	
	#	compute fidelity measure
	cpu.time.dm <- system.time({
		dm <- .fidelityStat(X, cluster, method, group, c, alternative, fast, verbose)
	})
	
	#	compute Fisher test
	
	#	get binary matrix if fidelity measure is based on abundances
	if (r.ind) X <- as.logical(obj)
	
	cpu.time.ft <- system.time({
		ft <- .fidelityFisher(X, cluster, group, alternative, fast, verbose)
	})
	
	if (verbose) {
		message("computed fidelity measure ", method, " in ",
			round(cpu.time.dm[3], 3), " sec", appendLF = FALSE)
		message(" and Fisher test in ",
			round(cpu.time.ft[3], 3), " sec")
	}
	
	#	perform bootstrap of diagnostic values
	if (nboot > 0) {
		ci <- .fidelityBootstrap(X, cluster, method, group, c, nboot, alpha, verbose)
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
