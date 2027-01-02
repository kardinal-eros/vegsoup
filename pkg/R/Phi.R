#	standardised Phi statistic
#	depreciated, maybe useful to speed up things where fidelity() is too slow
#	preferred method is fidelity(obj, func = "r.g")

setGeneric("Phi",
	function (obj)
		standardGeneric("Phi")
)
setMethod("Phi",
	signature(obj = "VegsoupPartition"),
	function (obj) {
	
	cnti <- contingency(obj)
	cnst <- constancy(obj)
	nc <- ncol(cnst)
	N <- nrow(obj)
	siz <- rep(as.vector(table(partitioning(obj))), each = nrow(cnst))
	S <- 1 / nc	# constant S (Tichy et al 2006)
	cs <- S * N	# new cluster sizes
	res <- cnst

	#	for all species and partitions at once
	outs <- rowSums(cnti) - cnti			# original n outside cluster
	oc <- cs * (cnti / siz)					# new n in cluster
	on <- (N - cs) * (outs / (N - siz))		# new n outside cluster
	total <- oc + on						# new total value
	r1 <- N * oc - total * cs
	r2 <- sqrt(total * cs * (N - total) * (N - cs))
	res[] <- r1 / r2
	
	res[is.na (res)] <- 0

	return(res)
}
)
