#	Fidelity measures
#	rewritten for vegsoup, originally based on function strassoc() of
#	package indicspecies by Miquel De Caceres

#	All measures are functions of sums in partitions and are computed
#	for all species at once, each returns a matrix of species by partitions.

#	notation follows Chytry et al. 2002:80
#	np: sums of species (rows) in partitions (columns), number of occurrences
#		for presence/absence data, otherwise sums of abundances
#	Np: number of plots in partitions
#	N: number of plots
#	c: maximum abundance of a species in a plot

#	sums of species in partitions
#	X: plots in rows, w: weights of plots
.sumPartitions <- function (X, cluster, w = NULL) {
	storage.mode(X) <- "double"
	if (!is.null(w)) X <- X * w
	t(rowsum(X, cluster))
}

#	repeat values of partitions for all species
.eachSpecies <- function (x, np) {
	rep(as.vector(x), each = nrow(np))
}

#	sums over partitions
.addPartitions <- function (x) {
	r <- numeric(nrow(x))
	for (i in seq_len(ncol(x))) r <- r + x[, i]
	return(r)
}

#	zero where x is zero, also if the measure is not defined
.zeroIf <- function (r, x) {
	r[which(x == 0)] <- 0
	return(r)
}

.zeroNA <- function (x) {
	x[is.na(x)] <- 0
	return(x)
}

#	phi (point biserial correlation), presence/absence
.r.s <- function (np, Np, N) {
	n <- rowSums(np)
	Np <- .eachSpecies(Np, np)
	.zeroNA((N * np - n * Np) / (sqrt(N * n - n^2) * sqrt(N * Np - Np^2)))
}

#	phi, group equalised, presence/absence
.r.g <- function (np, Np, N) {
	k <- ncol(np)
	C <- 1 / k
	npm <- .zeroNA((np / .eachSpecies(Np, np)) * (N * C))
	nm <- .addPartitions(npm)
	num <- npm - nm * C
	s2 <- (k * N * C) * nm - nm^2
	.zeroIf(num / sqrt(s2 * (C * (1 - C))), num)
}

#	phi, individual based
.r.ind.s <- function (np, Np, N, c) {
	n <- rowSums(np)
	Np <- .eachSpecies(Np, np)
	num <- N * np - n * Np
	.zeroIf(num / sqrt((N * c * n - n^2) * (N * Np - Np^2)), num)
}

#	phi, individual based, group equalised
.r.ind.g <- function (np, Np, N, c) {
	Ng <- N / ncol(np)
	npg <- Ng * (np / .eachSpecies(Np, np))
	ng <- .addPartitions(npg)
	num <- N * npg - ng * Ng
	.zeroIf(num / sqrt((N * c * ng - ng^2) * (N * Ng - Ng^2)), num)
}

#	square root of Indval A * Indval B
.s.ind.s <- function (np, Np, N, c) {
	.zeroIf(np / sqrt(rowSums(np) * c * .eachSpecies(Np, np)), np)
}

#	square root of Indval A.g * Indval B, group equalised
.s.ind.g <- function (np, Np, N, c) {
	m <- np / .eachSpecies(Np, np)
	.zeroIf(m / sqrt(.addPartitions(m) * c), np)
}

#	cosine, presence/absence
.cos.s <- function (np, Np, N) {
	.zeroNA(np / (sqrt(rowSums(np)) * sqrt(.eachSpecies(Np, np))))
}

#	cosine, group equalised, presence/absence
.cos.g <- function (np, Np, N) {
	m <- np / .eachSpecies(Np, np)
	m / sqrt(.addPartitions(m))
}

#	Indval, presence/absence
#	A: specificity, B: fidelity, group equalised A is based on frequencies
.indval <- function (np, Np, equalise, value = c("IndVal", "A", "B")) {
	value <- match.arg(value)
	B <- .zeroNA(np / .eachSpecies(Np, np))
	if (value == "B") return(B)
	A <- if (equalise) B else np
	A <- .zeroNA(A / rowSums(A))
	if (value == "A") return(A)
	return(sqrt(A * B))
}

#	Bruelheide's corrected u value, presence/absence
.u.s <- function (np, Np, N, value = c("hyp", "binB", "binA")) {
	n <- rowSums(np)
	Np <- .eachSpecies(Np, np)
	u <- np - n * (Np / N)
	#	continuity correction
	d <- np - n * Np / N
	u <- ifelse(d > 0.5, u - 0.5, ifelse(d < -0.5, u + 0.5, 0))
	u / switch(match.arg(value),
		hyp = sqrt((n * Np * (N - n) * (N - Np)) / (N^2 * (N - 1))),
		binB = sqrt(n * (Np / N) * (1 - Np / N)),
		binA = sqrt(Np * (n / N) * (1 - n / N)))
}

#	G statistic, presence/absence
.g.s <- function (np, Np, N) {
	n <- rowSums(np)
	Np <- .eachSpecies(Np, np)
	#	observed and expected frequencies
	g <- function (x, E) ifelse(x == 0, 0, x * log(x / E))
	g <- g(np, n * Np / N) +
		g(n - np, n * (N - Np) / N) +
		g(Np - np, (N - n) * Np / N) +
		g(N - Np - n + np, (N - n) * (N - Np) / N)
	#	Williams' correction
	q1 <- (N / n) + (N / (N - n)) - 1
	q2 <- (N / Np) + (N / (N - Np)) - 1
	2 * g / (1 + (q1 * q2) / (6 * N))
}

#	chi-square statistic with Yates correction, presence/absence
#	eq (13) Chytry et al 2002:82
.chi.s <- function (np, Np, N) {
	n <- rowSums(np)
	Np <- .eachSpecies(Np, np)
	r <- (N * (abs(N * np - n * Np) - (N / 2))^2) / (n * Np * (N - n) * (N - Np))
	#	not defined for species present in all plots
	r[n == N, ] <- 0
	return(r)
}

#	ratio between the value of each group and the highest value of all other groups
#	floor: lowest value other than zero, limits ratios if a species is absent
#	from all other groups
#	low: all ratios are zero if the highest value is below
.ratioGroups <- function (x, floor, low) {
	x <- .zeroNA(x)
	first <- cbind(seq_len(nrow(x)), max.col(x, "first"))
	zero <- x[first] < low
	x[x > 0 & x < floor] <- floor
	#	the highest value of the other groups is the highest value of all groups,
	#	except for the group that has it
	y <- x
	y[first] <- 0
	other <- x
	other[] <- x[first]
	other[first] <- y[cbind(seq_len(nrow(y)), max.col(y, "first"))]
	r <- x / pmax(other, floor)
	r[zero, ] <- 0
	return(r)
}

#	constancy ratio as defined in Willner et al. 2009, constancy in percent
.cr.s <- function (np, Np, N) {
	.ratioGroups(np / .eachSpecies(Np, np) * 100, floor = 1, low = 20)
}

#	total cover ratio as defined in Willner et al. 2009
#	total cover is the average cover in percent including zeros
.tcr.ind.s <- function (np, Np, N) {
	.ratioGroups(np / .eachSpecies(Np, np), floor = 0.1, low = 1)
}

#	select fidelity measure by name
.fidelityMethod <- function (np, Np, method = "r", c = 1, alternative = "greater") {
	Np <- as.numeric(Np)
	N <- sum(Np)
	r <- np
	r[] <- switch(method,
		"r" = .r.s(np, Np, N), # phi (point-biserial correlation coefficient)
		"r.g" = .r.g(np, Np, N), # phi, group equalised
		"cos" = .cos.s(np, Np, N), # cosine (Ochiai index)
		"cos.g" = .cos.g(np, Np, N), # cosine (Ochiai index), group equalised
		"r.ind" = .r.ind.s(np, Np, N, c), # phi individual based
		"r.ind.g" = .r.ind.g(np, Np, N, c), # phi individual based, group equalised
		"s.ind" = .s.ind.s(np, Np, N, c), # sqrt of Indval A times Indval B
		"s.ind.g" = .s.ind.g(np, Np, N, c), # sqrt of Indval A.g * Indval B, group equalised
		"IndVal.g" = .indval(np, Np, TRUE)^2, # Indval, group equalised, squared to agree with labdsv::indval()
		"IndVal" = .indval(np, Np, FALSE), # Indval
		"A.g" = .indval(np, Np, TRUE, "A"), # Indval A, group equalised
		"A" = .indval(np, Np, FALSE, "A"), # Indval A
		"B" = .indval(np, Np, FALSE, "B"), # Indval B
		"u.hyp" = .u.s(np, Np, N, "hyp"), # Bruelheide's corrected u value
		"u.binB" = .u.s(np, Np, N, "binB"), # Bruelheide's corrected u value uBinB
		"u.binA" = .u.s(np, Np, N, "binA"), # Bruelheide's corrected u value uBinA
		"g" = .g.s(np, Np, N), # G statistic
		"chi" = .chi.s(np, Np, N), # chi-square statistic with Yates correction
		"Fisher" = .fisherPval(np, rowSums(np), Np, N, alternative), # Fisher test
		"CR" = .cr.s(np, Np, N), # constancy ratio
		"TCR" = .tcr.ind.s(np, Np, N), # total cover ratio
		stop("unknown fidelity measure ", method, call. = FALSE))
	return(r)
}
