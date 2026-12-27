#	Fidelity measures
#	adapted and extended from strassoc.R by Miquel De C\'{a}ceres in package(indicspecies)

#	functions that compute diagnostic values by row, called from .fidelityMethod()
#	gmv: group membership vector (clusters)
#	sav: species abundance vector

#	Indval 1 and 2
.IndVal1 <- function (sav, gmv, group = NULL, ...) {
	gmv <- as.factor(gmv)
	means <- vector("numeric", nlevels(gmv))
	
	for (i in seq_len(nlevels(gmv))) {
		means[i] <- mean(sav[gmv == levels(gmv)[i]])
		if (is.na(means[i])) means[i] <- 0
	}
	if (is.null(group)) {	# indval1 for all groups
		indvals <- data.frame(matrix(0, nrow = nlevels(gmv), ncol = 3))
		row.names(indvals) <- levels(gmv)
		names(indvals) <- c("A.g", "B", "IndVal.g")
		
		for (i in seq_len(nlevels(gmv))) {
			indvals[i,1] <- ifelse(sum(means) > 0,
				means[i] / sum(means), 0)
			indvals[i,2] <- ifelse(sum(gmv == levels(gmv)[i]) > 0,
				sum((gmv == levels(gmv)[i]) & (sav > 0)) / sum(gmv == levels(gmv)[i]), 0)
			indvals[i,3] <- sqrt(indvals[i,1]*indvals[i,2])
		}
	}
	else {	# indval1 for one group
		indvals <- data.frame(matrix(0, nrow = 1, ncol = 3))
		row.names(indvals) <- c(group)
		names(indvals) <- c("A.g", "B", "IndVal.g")
		m <- mean(sav[gmv == group])
		if (is.na(m)) m <- 0
		indvals[1,1] <- ifelse(sum(means) > 0,
			m / sum(means), 0)
		indvals[1,2] <- ifelse(sum(gmv == group) > 0,
			sum((gmv == group) & (sav > 0)) / sum(gmv == group), 0)
		indvals[1,3] <- sqrt(indvals[1, 1] * indvals[1, 2])
	}
	return (indvals)
}

.IndVal2 <- function (sav, gmv, group = NULL, ...) {
	gmv <- as.factor(gmv)
	sums <- vector("numeric", nlevels(gmv))
	
	for (i in seq_len(nlevels(gmv)))
		sums[i] <- sum(sav[gmv == levels(gmv)[i]])

	# indval2 for all groups
	if (is.null(group)) { 
		indvals <- data.frame(matrix(0, nrow = nlevels(gmv), ncol = 3))
		row.names(indvals) <- levels(gmv)
		
		for (i in seq_len(nlevels(gmv))) {
			indvals[i, 1] <- ifelse(sum(sums) > 0,
				sums[i] / sum(sums), 0)
			indvals[i, 2] <- ifelse(sum(gmv == levels(gmv)[i]) > 0,
				sum((gmv == levels(gmv)[i]) & (sav > 0)) / sum(gmv == levels(gmv)[i]), 0)
			indvals[i, 3] <- sqrt(indvals[i, 1] * indvals[i, 2])
		}
	}
	# indval2 for one group
	else {
		indvals <- data.frame(matrix(0, nrow = 1, ncol = 3))
		row.names(indvals) <- c(group)
		sg <- sum(sav[gmv == group])
		indvals[1, 1] <- ifelse(sum(sums) > 0,
			sg / sum(sums), 0)
		indvals[1, 2] <- ifelse(sum(gmv == group) > 0,
			sum((gmv == group) & (sav > 0)) / sum(gmv == group), 0)
		indvals[1, 3] <- sqrt(indvals[1] * indvals[2])
	}
	names(indvals) <- c("A", "B", "IndVal")
	return(indvals)
}
	
#	phi (point biserial correlation)
.r.s <- function (sav, gmv, group = NULL, ...) {
	gmv <- as.factor(gmv)
	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(nlevels(gmv))) {
			r[i] <- cor(sav, gmv == levels(gmv)[i])
			if (is.na(r[i])) r[i] <- 0
		}
	}
	else {
		r <- cor(sav, ifelse(gmv == group, 1, 0))
		if (is.na(r)) r <- 0
	}
	return(r)
}

#	phi, group equalised
.r.g <- function (sav, gmv, group = NULL, ...) {
	gmv <- as.factor(gmv)
	npm <- vector("numeric", nlevels(gmv))
	k <- nlevels(gmv)
	N <- length(sav)
	nm <- l2m <- npmg <- 0
	C <- 1 / k

	for (i in seq_len(k)) {
		Np <- sum(gmv == levels(gmv)[i]) # N_p
		np <- sum(sav * (gmv == levels(gmv)[i])) # n_p
		n2p <- sum((sav^2) * (gmv == levels(gmv)[i]))
		npm[i] <- (np / Np) * (N * C)
		if (Np == 0) npm[i] <- 0
		nm <- nm + npm[i]
		a <- (n2p  /Np) * (N * C)
		if (Np == 0) a <- 0
		l2m <- l2m + a	   
		if (!is.null(group)) if (levels(gmv)[i] == group) npmg <- npm[i]
	}

	Nm <- k * N * C
	s2 <- (Nm * l2m) - (nm^2)
	g2 <- C * (1 - C)
	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(k)) {
			num <- npm[i] - (nm * C)
			r[i] <- num / sqrt(s2 * g2)
			if (num == 0) r[i] <- 0
			if (is.nan(r[i])) cat(l2m, " " , nm, "\n")
		}
	}
	else {
		num <- npmg-(nm*C)
		r <- num/sqrt(s2*g2)
		if (num == 0) r <- 0
	}
	return(r)
}

#	phi individual based
.r.ind.s <- function (sav, gmv, group = NULL, c = 1, ...) {
	gmv <- as.factor(gmv)
	N <- length(sav)
	asp <- sum(sav)
	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(nlevels(gmv))) {
			ni <- sum(gmv == levels(gmv)[i])
			aspi <- sum(sav * (gmv == levels(gmv)[i]))
			num <- (N * aspi) - (asp * ni)
			s2 <- N * c * asp - asp^2
			g2 <- N * ni - ni^2
			r[i] <- num / sqrt(s2 * g2)
			if (num == 0) r[i] <- 0
		}
	}
	else {
		ni <- sum(gmv == group)
		aspi <- sum(sav * (gmv == group))
		num <- (N * aspi) - (asp * ni)
		s2 <- N * c * asp - asp^2
		g2 <- N * ni - ni^2
		r <- num / sqrt(s2 * g2)
		if (num == 0) r <- 0
	}
	return(r)
}

#	phi individual based, group equalised
.r.ind.g <- function (sav, gmv, group = NULL, c = 1, ...) {
	gmv <- as.factor(gmv)
	aspig <- vector("numeric", nlevels(gmv))
	k <- nlevels(gmv)
	N <- length(sav)
	aspg <- 0
	nig <- N / k

	for (i in seq_len(k)) {
		aspig[i] <- (N / k) * (sum(sav * (gmv == levels(gmv)[i])) / sum(gmv == levels(gmv)[i]))
		aspg <- aspg + aspig[i]
		if (!is.null(group)) {
			if (group == levels(gmv)[i]) igroup <- i
		}
	}

	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(k)) {
			num <- (N * aspig[i]) - (aspg * nig)
			s2 <- N * c * aspg - aspg^2
			g2 <- N * nig - nig^2
			r[i] <- num / sqrt(s2 * g2)
			if (num == 0) r[i] <- 0
		}	 
	}
	else {
		num=(N*aspig[igroup])-(aspg*nig)
		s2 <- N * c * aspg - aspg^2
		g2 <- N * nig - nig^2
		r <- num / sqrt(s2 * g2)
		if (num == 0) r <- 0
	}
	return(r)
}

#	square root of Indval A * Indval B
.s.ind.s <- function (sav, gmv, group = NULL, c = 1, ...) {
	gmv <- as.factor(gmv)
	N <- length(sav)
	asp <- sum(sav)
	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(nlevels(gmv))) {
			ni <- sum(gmv == levels(gmv)[i])
			aspi <- sum(sav * (gmv == levels(gmv)[i]))
			r[i] <- aspi / sqrt(asp * c * ni)
			if (aspi == 0) r[i] <- 0
		}
	}
	else {
		ni <- sum(gmv == group)
		aspi <- sum(sav * (gmv == group))
		r <- aspi / sqrt(asp * c * ni)
		if (aspi == 0) r <- 0
	}
	return(r)
}

#	square root of Indval A.g * Indval B, group equalised
.s.ind.g <- function (sav, gmv, group = NULL, c = 1, ...) {
	gmv <- as.factor(gmv)
	N <- length(sav)
	k <- nlevels(gmv)
	asp <- 0
	
	for (i in seq_len(k)) {
	asp <- asp + sum(sav * (gmv == levels(gmv)[i])) / sum(gmv == levels(gmv)[i])
	}	 
	
	if (is.null(group)) {
		r <- vector("numeric", nlevels(gmv))
		for (i in seq_len(k)) {
			ni <- sum(gmv == levels(gmv)[i])
			aspi <- sum(sav * (gmv == levels(gmv)[i]))
			r[i] <- sqrt(((aspi / ni) * aspi) / (asp * c * ni))
			if (aspi == 0) r[i] <- 0
		} 
	}
	else {
		ni <- sum(gmv == group)
		aspi <- sum(sav * (gmv == group))
		#	r <- sqrt(((aspi / ni) * aspi) / (asp * c * ni))
		r <- sqrt(((aspi / ni)) / (asp * c))
		if (aspi == 0) r <- 0
	}
	return(r)
}

#	cosine
.cos.s <- function (sav, gmv, group = NULL, ...) {
	gmv <-  as.factor(gmv)
	r <- vector("numeric", nlevels(gmv))
	x1 <- as.numeric(sav)
	l1 <- sqrt(sum(x1 * x1))
	if (is.null(group)) {
		k <- nlevels(gmv)
		for (i in seq_len(k)) {
			x2 <- ifelse(gmv == levels(gmv)[i], 1, 0)
			l2 <- sqrt(sum(x2 * x2))
			r[i] <- (sum(x1 * x2) / (l1 * l2))
			if (is.na(r[i])) r[i] <- 0 
		}
	}
	else {
		x2 <- ifelse(gmv == group, 1, 0)
		l2 <- sqrt(sum(x2 * x2))
		r <- (sum(x1 * x2) / (l1 * l2))
		if (is.na(r)) r <- 0
	}
	return(r)
}

#	cosine, group eqalised
.cos.g <- function (sav, gmv, group = NULL, ...) {
	gmv <- as.factor(gmv)
	s <- 0
	k <- nlevels(gmv)
	if (is.null(group)) {
		n <- a <- r <- vector("numeric", nlevels(gmv))
		
		for (i in seq_len(k)) {
			n[i] <- sum(gmv == levels(gmv)[i])
			a[i] <- sum(sav * (gmv == levels(gmv)[i]))
			a2 <- sum((sav^2) * (gmv == levels(gmv)[i]))
			s <- s + (a2 / n[i])
		}
		
		for (i in seq_len(k)) r[i] <- (a[i] / n[i]) / sqrt(s)
	}
	else {
		for (i in seq_len(k)) {
			n <- sum(gmv == levels(gmv)[i])
			a2 <- sum((sav^2) * (gmv == levels(gmv)[i]))
			s <- s + (a2 / n)
		}
		
	r <- (sum(sav * (gmv == group)) / sum(gmv == group)) / sqrt(s)
	#	if (is.na(r)) r <- 0 
	}
	return(r)
}

#	Bruelheide's corrected u value
.u.s <- function (sav, gmv, group = NULL, ...) {

	r <- data.frame(matrix(0, nrow = nlevels(gmv), ncol = 3))
	row.names(r) <- levels(gmv)
	names(r) <- c("u", "u.binB", "u.binA")
	N <- length(sav)
	for (i in seq_len(nlevels(gmv))) { # loop over partitions

		n  <- sum(sav)	
		Np <- sum(gmv == levels(gmv)[i])
		np <- sum(sav * (gmv == levels(gmv)[i]))
		u <- np - (n * (Np / N))
		#	Bruelheide's correction	
		if (np - n * Np / N > 0.5) u <- u - 0.5
		if (np - n * Np / N < -0.5) u <- u + 0.5
		if (abs(np - n * Np / N) <= 0.5) u <- 0 # ?
		s.hyp <- sqrt((n * Np * (N -n) * (N - Np)) / (N^2 * (N - 1)))
		s.binB <- sqrt(n * (Np / N) * (1 - Np / N))
		s.binA <- sqrt(Np * (n / N) * (1 - n / N))
		r[i, 1] <- u / s.hyp
		r[i, 2] <- u / s.binB
		r[i, 3] <- u / s.binA
	}
	if (!is.null(group)) r <- r[group,]
	return(r)
}

#	G statistic
.g.s <- function (sav, gmv, group = NULL, ...) {

#	observed frequencies
	xm <- function (N, Np, n, np) { 
		res <- matrix(c(
			np,
			Np - np,
			n - np,
			N - Np - n + np), 2, 2)	
		res[is.nan(res)] <- 0
		return(res)	
	}

#	expected frequencies
	Em <- function (N, Np, n, np) { 
		res <- matrix(c(
			n * Np / N,
			(N - n) * Np / N,
			n * (N - Np) / N,
			(N - n) * (N - Np) / N), 2, 2)	
		res[is.nan(res)] <- 0
		return(res)
	}
	N <- length(sav)
	r <- vector("numeric", nlevels(gmv))

	for (i in seq_len(nlevels(gmv))) { # loop over partitions
		n <- sum(sav)
		Np <- sum(gmv == levels(gmv)[i])
		np <- sum(sav * (gmv == levels(gmv)[i]))
		x <- xm(N, Np, n, np)
		E <- Em(N, Np, n, np)
		g <- 0
		for (ii in 1:2){
			for (jj in 1:2){
				if (x[ii, jj] != 0) g <- g + x[ii, jj] * log(x[ii, jj] / E[ii, jj])
			}
		}
		g <- 2 * g
		#	Williams' correction
		q1 <- (N / n) + (N / (N - n)) - 1
		q2 <- (N / Np) + (N / (N - Np)) - 1
		q <- 1 + (q1 * q2) / (6 * N)
		
		r[i] <- g / q
	}
	if (!is.null(group)) r <- r[group]
	#	pval <- 1 - pchisq(r, df = 1)
	return(r)
}

#	chi-square statistic with Yates correction
.chi.s <- function (sav, gmv, group = NULL, ...) {

	r <- vector("numeric", nlevels(gmv))
	N <- length(sav)
	for (i in seq_len(nlevels(gmv))) { # loop over partitions
		n  <- sum(sav)	
		Np <- sum(gmv == levels(gmv)[i])
		np <- sum(sav * (gmv == levels(gmv)[i]))
		#	eq (13) Chytry et al 2002:82
		r[i] <- (N * (abs(N * np - n * Np) - (N / 2))^2) / (n * Np * (N - n) * (N - Np))
		#	not defined for species present in all plots
		if (n == N) r[i] <- 0
	}
	if (!is.null(group)) r <- r[group]
	return(r)
}

#	Fisher Test, adapted from isotab.R (package 'isopam')
.Fisher.s <- function (sav, gmv, group = NULL, alternative = alternative) {

	alternative <-  match.arg(as.character(alternative), c("greater","less","two.sided"))

	FisherPval <- function (x) {
		p <- NULL
		m <- sum(x[, 1])
		n <- sum(x[, 2])
		k <- sum(x[1, ])
		x <- x[1, 1]
		lo <- max(0, k - n)
		hi <- min(k, m)
		support <- lo:hi
		logdc <- dhyper(support, m, n, k, log = TRUE)

		dnhyper <- function (ncp) {
			d <- logdc + log(ncp) * support
			d <- exp(d - max(d))
			d / sum(d)
		}
		
		pnhyper <- function (q, ncp = 1, upper.tail = FALSE) {
			if (ncp == 1) {
				if (upper.tail)
					return(phyper(x - 1, m, n, k, lower.tail = FALSE))
				else
					return(phyper(x, m, n, k))
			}
			if (ncp == 0) {
				if (upper.tail)
					return(as.numeric(q <= lo))
				else
					return(as.numeric(q >= lo))
			}
			if (ncp == Inf) {
				if (upper.tail)
					return(as.numeric(q <= hi))
				else
					return(as.numeric(q >= hi))	
			}
			d <- dnhyper(ncp)
			if (upper.tail)
				sum(d[support >= q])
			else
				sum(d[support <= q])
		}

	p <- switch(alternative,
		less = pnhyper(x, 1),
		greater = pnhyper(x, 1, upper.tail = TRUE),
		two.sided = {
				relErr <- 1 + 10^(-7)
				d <- dnhyper(1)
				sum(d[d <= d[x - lo + 1] * relErr])
			})
	return(p)
}	

#	observed frequencies
	xm <- function (N, Np, n, np) {
		res <- matrix(c(
			np,
			Np - np,
			n - np,
			N - Np - n + np), 2, 2)
		res[is.nan(res)] <- 0
		return(res)	
	}

	r <- vector("numeric", nlevels(gmv))
	N <- length(sav)
	
	for (i in seq_len(nlevels(gmv))) { # loop over partitions
		n  <- sum(sav)
		Np <- sum(gmv == levels(gmv)[i])
		np <- sum(sav * (gmv == levels(gmv)[i]))
		r[i] <- FisherPval(xm(N, Np, n, np))
	}
	if (!is.null(group)) r <- r[group]
	return(r)
}

#	ratio between the value of each group and the highest value of all other groups
#	floor: lowest value other than zero, limits ratios if a species is absent
#	from all other groups
#	low: all ratios are zero if the highest value is below
.ratioGroups <- function (x, floor, low) {
	x[is.na(x)] <- 0
	if (max(x) < low) return(numeric(length(x)))
	x[x > 0 & x < floor] <- floor
	vapply(seq_along(x),
		FUN = function (i) x[i] / max(floor, x[-i]),
		FUN.VALUE = numeric(1))
}

#	constancy ratio as defined in Willner et al. 2009, constancy in percent
.cr.s <- function (sav, gmv, group = NULL, ...) {
	x <- vapply(levels(gmv),
		FUN = function (x) mean(sav[gmv == x] > 0) * 100,
		FUN.VALUE = numeric(1))
	r <- .ratioGroups(unname(x), floor = 1, low = 20)
	if (!is.null(group)) r <- r[group]
	return(r)
}

#	total cover ratio as defined in Willner et al. 2009
#	total cover is the average cover in percent including zeros
.tcr.ind.s <- function (sav, gmv, group = NULL, ...) {
	x <- vapply(levels(gmv),
		FUN = function (x) mean(sav[gmv == x]),
		FUN.VALUE = numeric(1))
	r <- .ratioGroups(unname(x), floor = 0.1, low = 1)
	if (!is.null(group)) r <- r[group]
	return(r)
}

#	select fidelity measure by name
.fidelityMethod <- function (sav, gmv, method = "r", group = NULL, c = 1, ...) {
		 if (method == "r")			a <- .r.s(sav, gmv, group) # phi (point-biserial correlation coefficient)
	else if (method == "r.g")		a <- .r.g(sav, gmv, group) # phi, group equalised
	else if (method == "cos")		a <- .cos.s(sav, gmv, group) # cosine (Ochiai index)
	else if (method == "cos.g")		a <- .cos.g(sav, gmv, group) # cosine (Ochiai index), group equalised
	else if (method == "r.ind")		a <- .r.ind.s(sav, gmv, group, c) # phi individual based
	else if (method == "r.ind.g")	a <- .r.ind.g(sav, gmv, group, c) # phi individual based, group equalised
	else if (method == "s.ind")		a <- .s.ind.s(sav, gmv, group, c) # sqrt of Indval A times Indval B
	else if (method == "s.ind.g")	a <- .s.ind.g(sav, gmv, group, c) # sqrt of Indval A.g * Indval B, group equalised
	else if (method == "IndVal.g")	a <- .IndVal1(sav, gmv, group)[, 3] # Indval, group equalised
	else if (method == "IndVal")	a <- .IndVal2(sav, gmv, group)[, 3] # Indval
	else if (method == "A.g")		a <- .IndVal1(sav, gmv, group)[, 1] # Indval A, group equalised
	else if (method == "A")			a <- .IndVal2(sav, gmv, group)[, 1] # Indval A
	else if (method == "B")			a <- .IndVal2(sav, gmv, group)[, 2] # Indval B
	else if (method == "u.hyp")		a <- .u.s(sav, gmv, group)[, 1] # Bruelheide's corrected u value
	else if (method == "u.binB")	a <- .u.s(sav, gmv, group)[, 2] # Bruelheide's corrected u value uBinB
	else if (method == "u.binA")	a <- .u.s(sav, gmv, group)[, 3] # Bruelheide's corrected u value uBinA
	else if (method == "g")			a <- .g.s(sav, gmv, group) # G statistic
	else if (method == "chi")		a <- .chi.s(sav, gmv, group) # chi-square statistic with Yates correction
	else if (method == "Fisher")	a <- .Fisher.s(sav, gmv, group, ...) # Fisher test
	else if (method == "CR")		a <- .cr.s(sav, gmv, group) # constancy ratio
	else if (method == "TCR")		a <- .tcr.ind.s(sav, gmv, group) # total cover ratio
	
	return(a)
}
