OptimStride <- function (x, k, ft.threshold = 1e-3, alternative = "greater", method = c("ward", "flexible", "pam", "kmeans", "wards", "fanny", "FCM", "KM", "optpart"), fast = FALSE, verbose = interactive(), ...) {

	stopifnot(inherits(x, "Vegsoup"))

	CALL <- match.call()

	#	test arguments before any computation starts
	if (missing(k)) stop("please supply k for stride")
	if (nrow(x) < 3) stop("need at least three plots")
	if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2) stop("k must be a single number of at least 2")
	k <- as.integer(k)
	if (k > nrow(x) - 1) {
		k <- nrow(x) - 1L
		warning("k can't exceed number of plots, set k to nrow(x) - 1")
	}
	.checkFtThreshold(ft.threshold)
	alternative <- match.arg(as.character(alternative), c("greater", "less", "two.sided"))

	#	a named list of methods
	#	twinspan is not one of the defaults, but available
	METHODS <- c(eval(formals(OptimStride)$method), "twinspan")
	if (is.function(method)) {
		M <- if (is.name(CALL$method)) as.character(CALL$method) else "FUN"
		method <- list(method)
		names(method) <- M
	}
	else {
		fun <- vapply(method, is.function, NA)
		M <- names(method)
		if (is.null(M)) M <- character(length(method))
		if (any(M[fun] == "")) stop("functions in argument method need names, e.g. list(\"ward\", average = f)")
		method <- as.list(method)
		method[!fun] <- lapply(method[!fun], match.arg, METHODS)
		M[!fun] <- unlist(method[!fun])
		names(method) <- M
	}
	if (any(M[vapply(method, is.function, NA)] %in% METHODS)) stop("name of function is also the name of a method")
	if (anyDuplicated(M)) stop("methods must not be duplicated")

	#	discard results of previous computations
	if (class(x) != "Vegsoup") x <- as(x, "Vegsoup")

	#	supply matrix and dist argument to speed up
	#	we don't need to calculate this in each step
	X <- as.matrix(x)
	Xd <- as.dist(x)

	cycle <- function (m, k, ...) {
		P <- partitioning(VegsoupPartition(x, k = k, method = m, X = X, Xd = Xd, ...))
		#	a function may drop plots
		as.integer(P[match(rownames(x), names(P))])
	}

	#	arguments of mclapply, others are for VegsoupPartition
	dots <- list(...)
	mc <- grepl("^mc[.]", names(dots))
	if (length(dots) == 0) mc <- logical(0)
	run <- function (m, k) do.call(cycle, c(list(m, k), dots[!mc]))

	P <- vector("list", length = length(method))
	names(P) <- M

	for (i in seq_along(method)) {
		if (as.logical(fast)) {
			if (verbose) message(M[i])
			r <- do.call(mclapply, c(list(2:k, function (y) run(method[[i]], y)), dots[mc]))
			#	errors in child processes are no more than warnings
			j <- vapply(r, function (y) is.null(y) || inherits(y, "try-error"), NA)
			if (any(j)) stop("method ", M[i], " failed: ", r[[which(j)[1]]], call. = FALSE)
		}
		else {
			if (verbose) pb <- txtProgressBar(min = 1, max = k, char = ".", width = 45, style = 3)
			r <- vector("list", length = k - 1)
			for (j in 2:k) {
				r[[j - 1]] <- run(method[[i]], j)
				if (verbose) setTxtProgressBar(pb, j)
			}
			if (verbose) close(pb)
		}
		P[[i]] <- matrix(c(rep(1L, nrow(x)), unlist(r)), nrow = nrow(x),
			dimnames = list(rownames(x), 1:k))
	}

	#	develop class VegsoupOptimstride
	r <- new("VegsoupOptimstride", x)

	os <- list(
		indicators = .strideIndicators(x, ft.threshold, alternative, P)[[1]],
		partitionings = P,
		settings = list(call = CALL,
			args = c(as.list(CALL)[-c(1,2)]),
			dist = x@dist, decostand = x@decostand, ncol = ncol(x)))
	os$settings$args$k <- k
	os$settings$args$method <- M
	os$settings$args$ft.threshold <- ft.threshold
	os$settings$args$alternative <- alternative

	r@optimstride <- os

	#	report if any significant indicator
	#	for at least one of the groups was found
	if (sum(unlist(os$indicators)) == 0) {
		warning("no faithful species, ft.threshold of ", ft.threshold, " seems to be too low?")
	}

	return(r)
}
