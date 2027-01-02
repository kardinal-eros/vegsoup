.SigFidelityVegsoupPartition <- function (obj, mode = 1, nperm = 999, alternative = "two.sided", verbose = TRUE) {

mode <- match.arg(as.character(mode), c("0","1"))
alternative <-  match.arg(as.character(alternative), c("greater","less","two.sided"))

X <- .asNumericObserved(obj)

n.species <- ncol(X)
n.sites <- nrow(X)  
U <- partitioningMatrix(obj) 
k = getK(obj)

cdm = matrix(1, nrow = n.species, ncol = k)
ddm = matrix(1, nrow = n.species, ncol = k)
  
if (mode == 0) {
	dm = t(X) %*% U
} else {
	aisp <- t(X) %*% U
	ni <- diag(t(U) %*% U)
	aispni <- sweep(aisp, 2, ni, "/")
	aispni[is.na(aispni)] <- 0 # check for division by zero
	s <- apply(aispni, 1, "sum")
	dm <- sweep(aispni, 1, s, "/")
	dm[is.na(dm)] <- 0 # check for division by zero
}
	 	
if (verbose) {
	pb <- txtProgressBar(min = 0, max = nperm,
		char = '.', width = 45, style = 3)
}
cpu.time <- system.time({
	for (p in seq_len(nperm)) {
		if (verbose) setTxtProgressBar(pb, p)
		pX <- as.matrix(X[sample(1:n.sites), ])
		if (mode == 0) {
			dmp <- t(pX)%*%U
		} else {
			aisp <- t(pX) %*% U
			ni <- diag(t(U) %*% U)
			aispni <- sweep(aisp,2, ni, "/")
			aispni[is.na(aispni)] <- 0 # check for division by zero
			s = apply(aispni, 1, "sum")
			dmp = sweep(aispni, 1, s, "/")
			dmp[is.na(dmp)] <- 0 # check for division by zero
		}
		if (alternative == "less") {
			cdm <- cdm + as.numeric(dmp <= dm)
		} else {
			if (alternative == "greater") {
				cdm <- cdm + as.numeric(dmp >= dm)
			} else {
				if (alternative == "two.sided") {
					cdm <- cdm + as.numeric(dmp >= dm) # greater
					ddm <- ddm + as.numeric(dmp <= dm) # less
				}
			}
		}
	}
}, gcFirst = FALSE)	# end system.time

if (verbose) close(pb)
	
if (alternative != "two.sided") {
	cdm <- cdm / (nperm + 1)
} else {
	cdm <- pmin(matrix(1, nrow = n.species, ncol = k),
	(2 * pmin(cdm,ddm)) / (nperm + 1))
}

rownames(cdm) <- colnames(X)
colnames(cdm) <- names(as.data.frame(U))

if (verbose) {
	cat("time to compute p-values based on",
	nperm, "permutations =", cpu.time[3], "sec",'\n')
}

p.Sidak = vector(mode = "numeric", length = n.species)
best = vector(mode = "numeric", length = n.species)
for (i in seq_len(n.species)) {
	best[i] = which(cdm[i, ] == min(cdm[i, ]))[1]
	p.Sidak[i] = (1 - (1 - min(cdm[i, ])) ^ k)
}

res <- list(stat = cdm, sidak = data.frame(best, p.Sidak))
return(invisible(res))
}

setGeneric("SigFidelity",
	function (obj, mode, ...)
		standardGeneric("SigFidelity")
)
setMethod("SigFidelity",
	signature(obj = "VegsoupPartition"),
	.SigFidelityVegsoupPartition
)
