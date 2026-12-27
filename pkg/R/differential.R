#	differential taxa according to Tsiripidis et al. (2009)

#	x: constancy of a single species in all clusters (percent)
#	returns "p" (positive), "n" (negative), "pn" (positive-negative) or "-"
.differential <- function (x) {
	#	proportions like 7 / 25 are not exact, values equal to a threshold must be found
	eps <- 1e-8
	#	x is at least twice y plus 20 percentage points
	high <- function (x, y) x >= 2 * y + 20 - eps
	#	x is at most half of y minus 10 percentage points
	low <- function (x, y) x <= y / 2 - 10 + eps
	#	mean of the first i values
	avg <- function (x, i) mean(x[seq_len(i)])

	k <- length(x)
	r <- rep("-", k)
	names(r) <- names(x)

	inc <- sort(x)
	dec <- rev(inc)

	#	step 1
	if (!high(dec[1], inc[1])) return(r)

	#	step 2, number of lowest values not differentiated from each other
	n.low <- 1
	while (n.low < k && !high(inc[n.low + 1], avg(inc, n.low))) n.low <- n.low + 1

	#	step 3, number of highest values not differentiated from each other
	n.high <- 1
	while (n.high < k && !low(dec[n.high + 1], avg(dec, n.high))) n.high <- n.high + 1

	#	step 4, lowest values must also be differentiated from the highest values
	i <- 1
	while (i < n.low && low(inc[i + 1], avg(dec, min(i, n.high)))) i <- i + 1
	mean.low <- avg(inc, i)

	#	step 5, highest values must also be differentiated from the lowest values
	i <- 1
	while (i < n.high && high(dec[i + 1], avg(inc, min(i, n.low)))) i <- i + 1
	mean.high <- avg(dec, i)

	#	step 6
	p <- high(x, mean.low)
	n <- low(x, mean.high)
	r[p] <- "p"
	r[n] <- "n"
	r[p & n] <- "pn"

	return(r)
}

setGeneric("differential",
	function (obj, ...)
		standardGeneric("differential")
)

setMethod("differential",
	signature(obj = "VegsoupPartition"),
	function (obj, min.size = 20, ...) {
		if (getK(obj) == 1) {
			message("results are meaningless with k = ", getK(obj))
			return(NULL)
		}

		n <- partitions(obj)
		if (any(n < min.size)) {
			message("less than ", min.size, " plots in partition(s) ",
				paste(names(n)[n < min.size], collapse = ", "),
				", differential taxa may be unreliable")
		}

		#	constancy rounds percentages
		x <- constancy(obj, percentage = FALSE) * 100
		r <- t(apply(x, 1, .differential))
		dimnames(r) <- dimnames(x)

		#	a full differential taxon is differentiating for all partitions
		i <- rowSums(r != "-")
		type <- factor(ifelse(i == ncol(r), "full", ifelse(i > 0, "partial", "none")),
			levels = c("full", "partial", "none"))
		names(type) <- rownames(r)

		return(list(differential = r, type = type, constancy = x))
	}
)
