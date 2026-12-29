#	p-values of Fisher tests for all species and partitions
#	n_pi: number of occurrences in partitions, species in rows
#	n_i: species frequencies, N_pi: number of plots in partitions, N: number of plots
#	contingency table and notation follow Bruelheide (1995, 2000)
#	cited in Chytry et al 2002:80
.fisherPval <- function (n_pi, n_i, N_pi, N, alternative) {
	x <- as.vector(n_pi)
	n <- rep(as.vector(n_i), times = ncol(n_pi))
	N_p <- rep(as.vector(N_pi), each = nrow(n_pi))
	
	r <- n_pi
	r[] <- switch(alternative,
		greater = phyper(x - 1, N_p, N - N_p, n, lower.tail = FALSE),
		less = phyper(x, N_p, N - N_p, n),
		two.sided = {
			#	many species share the same table
			key <- paste(x, n, N_p)
			u <- which(!duplicated(key))
			p <- vapply(u, function (i) {
				lo <- max(0, n[i] - (N - N_p[i]))
				support <- lo:min(n[i], N_p[i])
				d <- dhyper(support, N_p[i], N - N_p[i], n[i], log = TRUE)
				d <- exp(d - max(d))
				d <- d / sum(d)
				relErr <- 1 + 10^(-7)
				sum(d[d <= d[x[i] - lo + 1] * relErr])
			}, 0)
			p[match(key, key[u])]
		})
	return(r)
}

setGeneric("FisherTest",
	function (obj, ...)
		standardGeneric("FisherTest")
)

setMethod("FisherTest",
	signature(obj = "VegsoupPartition"),
	function (obj, alternative = "greater") {
	#	OptimClass (Tichy et al. 2010)
	#	tests the right-tailed hypothesis (alternative = "greater")

	#	borrowed from fisher.test in package stats
	alternative <- match.arg(as.character(alternative),
		c("greater","less","two.sided"))
	
	N <- nrow(obj)                    # number of plots
	n_i <- colSums(as.logical(obj))   # species frequencies
	N_pi <- table(partitioning(obj))  # number of plots in partition
	n_pi <- contingency(obj)          # number of occurrences in partition
	
	r <- .fisherPval(n_pi, n_i, N_pi, N, alternative)
	return(r)
	}
)

setMethod("FisherTest",
	signature(obj = "VegsoupPartitionFidelity"),
	function (obj) {
		return(obj@fisher.test)
	}
)