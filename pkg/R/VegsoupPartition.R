#	to do: implement formula interface for method, high priority

#	optional argument or its default
.dots <- function (name, default, ...) {
	r <- list(...)[[name, exact = TRUE]]
	if (is.null(r)) default else r
}

#	low level function to allow distance matrix as argument Xd and raw species matrix as argument X
#	this speeds up calculation in OptimStride() 
.VegsoupPartition <- function (obj, k, method = c("flexible", "ward", "pam", "kmeans", "optpart", "wards", "fanny", "FCM", "KM", "twinspan", "external"), clustering, polish = FALSE, seed = NULL, verbose = FALSE, X, Xd, alpha = 0, range = Inf, ...) {

	CALL <- match.call()
	
	#	set seed
	if (!is.null(seed)) set.seed(seed)
	
	if (!inherits(obj, "Vegsoup"))	stop("Need object of class Vegsoup")
	obj <- .addLabels(obj)

	if (missing(k) & missing(clustering)) {
		k = 1
		message("argument k missing, set to ", k)
	}	

	#	for class "Vegsoup"
	if (missing(k) & missing(clustering)) {
		stop("Need a value of k or optional clustering vetcor")
	}

	#	test function arguments
	if (missing(method) & missing(clustering)) {
		# the default
		M <- method <- "flexible"
		if (verbose) cat("... Set default option", M)
	}
	else {
		if (inherits(method, "function")) {
			M <- "FUN"
			expr <- method
		}
		else {
			# what we have in the function signature
			METHODS <- c("flexible", "ward", "pam",
						 "kmeans", "optpart", "wards", "fanny",
						 "FCM", "KM", "twinspan", "external")
			M <- match.arg(method, METHODS)
		}
	}

	#	names of partitions, only for method external
	L <- character(0)

	#	tests method external and argument clustering
	if (M != "FUN") {
		if (!missing(clustering) | match.arg(method) == "external") {
			if (missing(clustering))
				message("selected method external but clustering is missing")

			M <- method <- "external"
			
			variable <- FALSE
			#	a single plot can have a single value
			if (length(clustering) == 1 && !(nrow(obj) == 1 && is.numeric(clustering))) {
				sel <- pmatch(clustering, names(obj))
				if (!is.na(sel)) {
					clustering <- as.vector(sites(obj)[, sel])
					variable <- TRUE
				}
				else {
					stop("if length of clustering is 1",
					" the argument has to match a column name of sites(obj)")
				}
			}
			
			if (length(clustering) == nrow(obj)) {
				k <- length(unique(clustering))
				#	numbers have no meaning, except those of the sites data
				if ((!is.numeric(clustering) || variable) && !anyNA(clustering)) {
					L <- levels(factor(clustering))
					if (base::identical(L, as.character(seq_along(L)))) L <- character(0)
				}
				#	a factor is not a vector, keep the order of its levels
				if (is.factor(clustering)) clustering <- as.integer(factor(clustering))
				if (verbose) {
					cat("use supplied vector, number of partitions ",
						ifelse(is.integer(k), k, as.integer(k)))
				}	
			}
			else {
				stop("length of clustering vector and nrow(obj) must match",
					dim(obj), length(clustering))
			}
		}
	}

	#	species and distance matrices
	#	use supplied arguments if available
		
	if (any(names(CALL) == "X")) { #missing(X)
		stopifnot(inherits(X, "matrix"))	# message("use X")
	}
	else {
		X <- as.matrix(obj)
	}	
	
	if (M != "external" || polish) { # need Xd
		if (any(names(CALL) == "Xd")) {
			stopifnot(inherits(Xd, "dist")) # message("use Xd")
		}
		else {
			Xd <- as.dist(obj) # saves time
		}
	}
	
	#	location of plots
	if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0 || alpha > 1)
		stop("alpha must be a single number between 0 and 1")
	if (alpha > 0) {
		if (any(M == c("external", "kmeans", "twinspan")))
			stop("alpha has no effect for method ", M, ", it needs dissimilarities")
		.testRange(range)
		Xd <- .mixLocation(Xd, .kilometers(obj), alpha, range)
	}
	
	
	#	method switch
	if (k > 1) {
		switch(M,
			ward = {
				P <- agnes(Xd, method = "ward",
					keep.diss = FALSE, keep.data = FALSE) # save time and memory
					#	no meaningful additional arguments, because of inherits(Xd, "dist")
					#	method is defined by switch itself,
					#	there is switch flexible for setting par.method
					#	, ...)
			}, flexible = {
				#	the commonly used value of beta (0,25)
				a <- 0.625     # alpha
				b <- 1 - 2 * a # beta
				P <- agnes(Xd, method = "flexible",
					keep.diss = FALSE, keep.data = FALSE, # save time and memory
					par.method = c(a, a, b, 0))
					#	as.above because of inherits(Xd, "dist")
					#	, ...)
			}, pam = {
				P <- pam(Xd, k = k, diss = TRUE)
					#	as above, except do.swap = FALSE
					#	, ...)
			}, optpart = {
				# OPTPART/FLEX, initialize with flexible beta												
				alpha <- 0.625
				beta = 1 - 2 * alpha
				P <- agnes(Xd, method = "flexible",
					keep.diss = FALSE, keep.data = FALSE, # save time and memory
					par.method = c(alpha, alpha, beta, 0))				

				G <- cutree(P, k)
				P <- .optpart(G, Xd)
					#	should accept: maxitr = 100, mininc = 0.001, maxdmu = 1
					#	, ...)
			}, kmeans = {
				if (verbose) cat("kmeans doesn't use distance matrices, ignore", vegdist(obj))
				P <- kmeans(X, centers = k)
					#	could accept: iter.max = 10, nstart = 1, algorithm
					#	, ...)
			}, wards = {
				P <- hclust(Xd, method = "ward.D")
					#	members != NULL, dissimilarity matrix between clusters
					#	instead of dissimilarities between singletons is not
					#	meaningful
					#	, ...)
			}, fanny = {
				#	the value of memb.exp is an issue with fanny()
				#	we lower default value to prevent fanny()
				#	complaining about "memberships are all very close to 1/k"
				#	we keep the value very crisp at 1.1
				#	was: length(grep("memb.exp", deparse(CALL), fixed = TRUE)) < 1
				m <- .dots("memb.exp", 1.1, ...)
				P <- fanny(Xd, k = k, diss = TRUE, memb.exp = m,
					# in any case, we save memory allocation time here
					cluster.only = TRUE, keep.diss = FALSE, keep.data = FALSE)
					#	ignore: diss and k 
					#	stand = FALSE, we get standardisation from obj
					#	should accept: iniMem.p = NULL, maxit = 500, tol = 1e-15
					#	, ...)
			}, FCM = {
				#	as with fanny()	we need to take care for m (membership exponent)
				m <- .dots("m", 1.1, ...)
				P <- vegclustdist(Xd, mobileMemb = k, method = "FCM", m = m)
				#	more options available
				#	, ...)
			}, KM = {
				P <- vegclustdist(Xd, mobileMemb = k, method = "KM")
				#	more options available
				#	, ...)
			}, twinspan = {
				#	pseudospecies are defined by cover, regardless of X
				P <- .twinpartition(.cast(obj, "numeric"), k = k, Xd = Xd, ...)
			}, external = {
				P <- clustering
			}, FUN = {
				P <- do.call(expr, args = list(Xd = Xd, X = X, k = k))
			}
		)
	}
	else {
		P <- NULL
		M <- ""
	} # end if (k > 1)

	#	retrieve partitioning vector
	#	for methods in the function signature
	if (M != "FUN") {
		#   handle k = 1
		if (inherits(P, "NULL")) {
			G <- rep(1, nrow(obj))
			names(G) <- rownames(obj)
		}	
		#	otherwise retrieve partitioning vector from methods
		if (inherits(P, "agnes") | inherits(P, "hclust")) {
			G <- cutree(P, k)
			names(G) <- rownames(obj)
		}
		if (inherits(P, "fanny")) {
			G <-  P$clustering
			names(G) <- rownames(obj)
			#	save memberhsip matrix
			mm <- P$membership
			colnames(mm) <- paste0("M", 1:k)
			sites(obj) <- cbind(sites(obj), mm)
		}
		if (inherits(P, "vegclust")) { # & M == "FCM"
			G <- as.numeric(as.factor(defuzzify(P)$cluster))
			if (length(unique(G)) != k) {
			G <- as.numeric(as.factor(defuzzify(P, method = "cut", alpha = 0.5)$cluster))
			names(G) <- rownames(obj)
			}
			if (is.null(names(G))) names(G) <- rownames(obj) # for KM!
		}	
		if (inherits(P, "kmeans")) {
			G <- P$cluster
		}
		if (inherits(P, "pam")) {
			G <- P$clustering
		}
		if (inherits(P, "partana")) {
			G <- P$clustering
			names(G) <- rownames(obj)
		}
		if (is.vector(P)) { # methods external and twinspan
			G <- as.numeric(factor(P))
			# warning: prone to error if clustering is not selected from sites!
			names(G) <- rownames(obj)
			if (verbose && M == "external") {
				print(data.frame(clustering = levels(factor(clustering)),
					assigned = as.numeric(factor(levels(factor(clustering)))) )
				)
			}
		}
	}
	#	for function interface
	else {
		G <- P
		if (length(G) != nrow(obj)) {
			if (length(names(G)) > 0) {
				warning("lost ", nrow(obj) - length(G), " plots", call. = FALSE)
				obj <- obj[match(names(G), rownames(obj)), ]
			}
			else {
				stop("result of FUN should have names if subsetted")
			}
		}
		else {
			#! might be an issue if FUN permutes order
			names(G) <- rownames(obj)
		}
	}	
	#	if method returns singleton try to refine clustering
	#	using optimal sil widths (polish = TRUE)
	#	may consume significant cpu time!	
	out.G <- any(as.vector(table(G)) == 1)
	
	if (verbose) {
		if (out.G) message("single member groups detected!")
	} 
	if (out.G && polish) {
		if (verbose) cat("\n... try to resolve using function optsil")
		opt <- .optsil(G, Xd, k^2)
		G.opt <- opt$clustering
		names(G.opt) <- rownames(obj)
		if (any(as.vector(table(G.opt)) == 1)) {
			message("did not succeed in reallocation")
		}
		else {
			method <- c(method, "optsil")
			if (length(L) > 0) L <- L[opt$kept]
			G <- G.opt
		}
	}
	
	#	develop class VegsoupPartition from class Vegsoup
	#	slots of derived classes, for example fidelity values, don't apply to a new partition
	if (inherits(obj, "VegsoupPartition") && class(obj) != "VegsoupPartition") {
		obj <- as(obj, "VegsoupPartition")
	}
	r <- new("VegsoupPartition", obj)
	#	assign class slots
	r@part <- G
	r@partitioning.method <- ifelse(M != "FUN", M, paste(CALL$method, "<-", deparse(method)[1]))
	r@k <- length(unique(G))
	r@labels <- L
	
	return(r)
}

#	partition computed by OptimStride(), NULL if it has to be computed
#	needed for methods that start at random or take further arguments (twinspan) and for functions,
#	others give the same result again
.fromOptimstride <- function (obj, k, method) {
	os <- obj@optimstride
	if (!is.character(method) || length(method) != 1 || !any(method == vegsoup::method(obj))) return(NULL)
	#	a function that was given a name
	fun <- !any(method == c(eval(formals(OptimStride)$method), "twinspan"))
	if (!fun) {
		if (!any(method == c("kmeans", "FCM", "KM", "twinspan")) || k < 2 || k > getK(obj)) return(NULL)
		if (is.null(os$partitionings) ||
			!identical(os$settings$dist, obj@dist) || !identical(os$settings$decostand, obj@decostand)) return(NULL)
		if (!identical(rownames(os$partitionings[[1]]), rownames(obj)) || os$settings$ncol != ncol(obj)) return(NULL)
	}
	else {
		if (k < 2 || k > getK(obj)) stop("k must be between 2 and ", getK(obj), " for method ", method, call. = FALSE)
	}
	p <- .stridePartitionings(obj)[[method]][, k]
	obj <- as(obj, "Vegsoup")
	if (anyNA(p)) {
		warning("lost ", sum(is.na(p)), " plots", call. = FALSE)
		obj <- obj[!is.na(p), ]
		p <- p[!is.na(p)]
	}
	r <- .VegsoupPartition(obj, clustering = as.vector(p))
	r@partitioning.method <- method
	return(r)
}

#	exported function
VegsoupPartition <- function (obj, k, method = c("flexible", "ward", "pam", "kmeans", "optpart", "wards", "fanny", "FCM", "KM", "twinspan", "external"), clustering, polish = FALSE, seed = NULL, verbose = FALSE, alpha = 0, range = Inf, ...) {
	
	#	use results of OptimStride()
	if (inherits(obj, "VegsoupOptimstride") && missing(clustering)) {
		if (missing(k)) {
			b <- which.max(obj)
			if (missing(method)) {
				method <- names(which.max(apply(optimclass1(obj), 1, max)))
			}
			if (!is.character(method) || length(method) != 1 || !any(method == names(b))) {
				stop("argument k is missing and method is not one of ",
					paste(names(b), collapse = ", "), call. = FALSE)
			}
			k <- b[[method]]
			message("maximum of OptimClass1, set k to ", k, " and method to ", method)
		}
		if (!missing(method) && is.null(seed) && !polish && identical(as.numeric(alpha), 0) && ...length() == 0) {
			r <- .fromOptimstride(obj, k, method)
			if (!is.null(r)) return(r)
		}
	}
	
	.VegsoupPartition(obj = obj, k = k, method = method, clustering = clustering, polish = polish,
		seed = seed, verbose = verbose, alpha = alpha, range = range, ...)
}
