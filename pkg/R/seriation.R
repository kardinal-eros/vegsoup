#	arrange an unpartitioned data set
setGeneric("seriation",
	function (obj, method, mode, ...)
		standardGeneric("seriation")
)
setMethod("seriation",
	signature(obj = "Vegsoup"),
	function (obj, method, mode, ...) {

	if (missing(method)) {
		method  <- "dca"
	}
	else {
		METHODS <- c("dca", "hclust", "ward", "flexible", "packed")
		method <- match.arg(method, METHODS)
	}
	if (!missing(mode)) {
		MODES <- c("R", "Q")
		mode <- match.arg(toupper(mode), MODES)
	}
	
	ij <- .seriationOrder(obj, method, ...)
	if (!missing(mode)) {
		if (mode == "R") {
			res <- obj[, ij$j]
		}
		if (mode == "Q") {
			res <- obj[ij$i, ]
		}
	}
	else {
		res <- obj[ij$i, ij$j]
	}
	return(res)
	}
)

#	names of plots (i) and species (j) in the order of the selected method
.seriationOrder <- function (obj, method, ...) {
	if (!method %in% c("dca", "packed")) {
	#	distance matrices
	Id <- as.dist(obj)
	#	as.dist lost argument mode = "R", generic is missing ... argument,
	#	as.matrix has a dots ... argument, we use this option!
	Jd <- vegan::vegdist(as.matrix(obj, mode = "R"),
		method = vegdist(obj))	
	#Jd <- as.dist(obj, "logical", mode = "R")	
	}
	switch(method, dca = {
		use <- try(decorana(obj, ...), silent = TRUE) # as.matrix dispatch
		if (inherits(use, "try-error")) {
			use <- NULL
		}	
		if (is.list(use)) {	
			tmp <- scores(use, choices = 1, display = "sites")
			i <- order(tmp)
			j <- try(order(scores(use, choices = 1, 
				  display = "species")))
			if (inherits(j, "try-error")) {
				j <- order(wascores(tmp, obj))
			}
		}
		else {
			i <- 1:dim(obj)[ 1 ]
			j <- 1:dim(obj)[ 2 ]
		}
		}, hclust = {
			i <- hclust(Id,
				method = "ward.D")$order
			j <- hclust(Jd,
				method = "ward.D")$order
		}, ward = {
			i <- agnes(Id, diss = TRUE,
				method = "ward")$order
			j <- agnes(Jd, diss = TRUE,
				method = "ward")$order
		}, flexible = {
		   	alpha <- 0.625
	   		beta = 1 - 2 * alpha
		   	i <- agnes(Id, method = "flexible",
		   		par.method = c(alpha, alpha, beta, 0))$order
	   		j <- agnes(Jd, method = "flexible",
	   			par.method = c(alpha, alpha, beta, 0))$order
		}, packed = {
			i <- order(rowSums(obj), decreasing = TRUE)
			j  <- order(colSums(obj), decreasing = TRUE)
		}
	)
	return(list(i = rownames(obj)[i], j = colnames(obj)[j]))
}

setMethod("seriation",
	signature(obj = "VegsoupPartition"),
	function (obj, method, mode, ...) {
		if (missing(method)) method <- "dca"
		no.mode <- missing(mode)
		res <- lapply(seq_len(getK(obj)), function (i) {
			x <- as(partition(obj, i), "Vegsoup")
			#	nothing to order
			if (nrow(x) < 3) return(rownames(x))
			if (no.mode) x <- seriation(x, method, ...)
			else x <- seriation(x, method, mode, ...)
			rownames(x)
		})
		res <- obj[ unlist(res), ]
		
		return(res)
	}
)
