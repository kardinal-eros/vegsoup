if(!isGeneric("confusion")) {
setGeneric("confusion",
	function (obj1, obj2)
		standardGeneric("confusion")
) }

#	compute Goodman and Kruskal's Lambda
".lambda" <- function (x) {
	#	n <- sum(t)
	#	e1 <- sum(apply(t, 1, max), apply(t, 2, max))
	#	e2 <- max(rowSums(t)) + max(colSums(t))
	#	r <- 0.5 * (e1 - e2) / (n - 0.5 * e2)
	#	r <- (e1 - e2) / (n - e2)
		
	n <-  2 * sum(x)
	e1 <- sum(apply(x, 1, max)) + sum(apply(x, 2, max))
	e2 <- max(rowSums(x)) + max(colSums(x))
	r <- (e1 - e2) / (n - e2)
	
	#	r <- (sum(apply(x, 1, max)) + sum(apply(x, 2, max)) - max(rowSums(x)) - max(colSums(x))) /
	#	(n -  max(rowSums(x)) - max(colSums(x)))
	return(r)
}

#	compute overall accuracy, Cohen's Kappa and Goodman and Kruskal's Lambda
".confusion" <- function (t, N) {
	stopifnot(is.table(t))
	D <- sum(diag(t))
	P <- D / N * 100 # percentage correct
	S <- sum(rowSums(t) * colSums(t))
		
	#	calculate Cohen's kappa measure of agreement
	K <- (c(N * D) - S) / (N^2 - S)

	#	calculate Goodman and Kruskal's lambda	
	L <- .lambda(t)			
	r <- list(confusion = t, correct = P, kappa = K, lambda = L)
		
	return(r)
}

#	contingency table of two partitionings of the same plots,
#	reference (observed) as row margins, comparison (predicted) as column margins
#	partitions with the same name correspond to each other, if there are none those
#	with the same number
.crosstab <- function (obj1, obj2) {
	p1 <- partitioning(obj1)
	p2 <- partitioning(obj2)
	if (length(p1) != length(p2) || !setequal(names(p1), names(p2))) {
		stop("obj1 and obj2 need the same plots", call. = FALSE)
	}
	p2 <- p2[match(names(p1), names(p2))]
	
	l1 <- .partitionLabels(obj1)
	l2 <- .partitionLabels(obj2)
	if (length(l1) > 0 || length(l2) > 0) {
		n1 <- partitionNames(obj1)
		n2 <- partitionNames(obj2)
		if (length(intersect(n1, n2)) > 0) {
			l <- union(n1, n2)
			f <- function (p, n) factor(n[match(p, sort(unique(p)))], levels = l)
			return(table(f(p1, n1), f(p2, n2)))
		}
		if (length(l1) > 0 && length(l2) > 0) {
			message("there are no common names of partitions, compare by number")
		}
	}
	if (getK(obj1) != getK(obj2))
		stop("Numbers of k differ for obj1 (", getK(obj1), ") ",
			"and obj2 (", getK(obj2), ")!", call. = FALSE)
	return(table(p1, p2, dnn = c("", "")))
}

setMethod("confusion",
	signature(obj1 = "VegsoupPartition",
		obj2 = "VegsoupPartition"),
	function (obj1, obj2) {

		t <- .crosstab(obj1, obj2)
		N <- sum(t)
		
		r <- .confusion(t, N)

		return(r)
	}
)