#	Differential Value of species and Total Differential Value (TDV) of a
#	partition according to Monteiro-Henriques (2025)

#	x: presence/absence matrix, plots in rows
#	p: integer vector of partitions, 1 to k
.tdv <- function (x, p) {
	n <- tabulate(p)                        # number of plots
	a <- rowsum(x, p)                       # number of occurrences
	absent <- colSums((a == 0) * n)         # plots in partitions without the species
	#	share of these plots among all plots outside a partition
	outer <- outer(1 / (sum(n) - n), absent)
	r <- colSums(a / n * outer) / colSums(a > 0)
	return(r)
}

#	optimise the Total Differential Value
.opttdv <- function (x, p, maxitr = 100, minsiz = 5) {
	k <- max(p)
	r <- .Fortran(F_opttdv,
			pa = as.integer(x),
			numplt = nrow(x),
			numspc = ncol(x),
			clustering = as.integer(p),
			numcls = as.integer(k),
			maxitr = as.integer(maxitr),
			minsiz = as.integer(minsiz),
			numitr = 0L,
			tdv = 0,
			cnt = integer(k * ncol(x)),
			clssiz = integer(k))
	return(r[c("clustering", "tdv", "numitr")])
}

setGeneric("tdv",
	function (x, ...)
		standardGeneric("tdv")
)

setMethod("tdv",
	signature(x = "VegsoupPartition"),
	function (x, ...) {
		if (getK(x) == 1) {
			message("results are meaningless with k = ", getK(x))
			return(NULL)
		}

		m <- as.logical(x)
		p <- as.integer(.clustify(partitioning(x)))
		r <- .tdv(m, p)

		return(list(
			tdv = mean(r),
			diffval = r,
			partitions = colSums(rowsum(m, p) > 0)))
	}
)
