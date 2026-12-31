#	reallocation of plots by silhouette widths, REMOS1 and REMOS2

require(vegsoup)

f <- vegsoup:::.remos

#	the algorithms in plain R after Appendix S1 of Lengyel et al. (2021)
#	differs in that the partition stored for an iteration is the one the
#	silhouette widths belong to, and not the one after reallocation, and in that
#	the first of several equally good partitions is returned
reference <- function (d, g, lim, method) {
	p <- list()
	u <- w <- numeric(0)
	repeat {
		s <- cluster::silhouette(g, d)
		b <- s[, 2]
		s <- s[, 3]
		p <- c(p, list(g))
		u <- c(u, sum(s < 0))
		w <- c(w, sum(abs(s[s < 0])))
		if (min(s) >= lim) break
		i <- if (method == 1) which.min(s) else which(s < lim)
		g[i] <- b[i]
		if (any(sapply(p, identical, g))) break
	}
	i <- which(u == min(u))
	i <- i[w[i] < min(w[i]) + 1e-10][1]
	return(list(clustering = p[[i]], bstitr = i, numneg = u[i], sumneg = w[i]))
}

compare <- function (d, g) {
	g <- as.integer(g)
	for (method in 1:2) {
		for (lim in c(-0.001, 0, -0.1)) {
			r <- f(d, g, lim = lim, method = method)
			s <- reference(d, g, lim, method)
			stopifnot(r$clustering == s$clustering, r$bstitr == s$bstitr)
			stopifnot(r$numneg == s$numneg, all.equal(r$sumneg, s$sumneg))
		}
	}
}

data(windsfeld)
vegdist(windsfeld) <- "bray"
#	with k = 6 and k = 10 REMOS2 ends in a loop, with k = 12 a partition vanishes
for (k in c(2, 6, 10, 12)) {
	x <- VegsoupPartition(windsfeld, k = k)
	compare(as.dist(x), partitioning(x))
}
set.seed(1)
for (i in 1:20) {
	y <- matrix(rnorm(120), 40)
	compare(dist(y), rep(1:4, 10))
}

#	the number of iterations can be limited, the first only evaluates
d <- dist(y)
g <- rep(1:4, 10)
stopifnot(f(d, g, maxitr = 1)$clustering == g)
stopifnot(f(d, g, maxitr = 3)$numitr == 3)

#	identical plots, all distances within partitions are zero
y <- matrix(rep(c(0, 1, 5), each = 5), ncol = 1)
g <- rep(1:3, each = 5)
r <- f(dist(y), g)
stopifnot(r$clustering == g, r$numneg == 0, r$numitr == 1)
g[1] <- 2
stopifnot(f(dist(y), g)$clustering == rep(1:3, each = 5))

#	reallocation that leaves a single partition is not a solution
y <- c(0, 0, 0, 0, 1, 1)
r <- f(dist(y), c(1, 1, 1, 2, 2, 2), method = 2)
stopifnot(length(unique(r$clustering)) == 2)

#	missing distances
d[1] <- NA
stopifnot(inherits(try(f(d, rep(1:4, 10)), silent = TRUE), "try-error"))

#	method for class VegsoupPartition, all partitions are numbered from 1 to k
for (k in c(6, 10, 13)) {
	x <- VegsoupPartition(windsfeld, k = k)
	for (method in 1:2) {
		o <- remos(x, method = method)
		stopifnot(validObject(o), length(partitioning(o)) == nrow(x))
		stopifnot(identical(names(partitioning(o)), rownames(x)))
		stopifnot(sort(unique(partitioning(o))) == seq_len(getK(o)))
		s <- function (x) sum(cluster::silhouette(partitioning(x), as.dist(x))[, 3] < 0)
		stopifnot(s(o) < s(x))
	}
}
stopifnot(getK(o) == 12) # one partition disappears

#	meaningless for a single partition
x <- VegsoupPartition(windsfeld, k = 1)
stopifnot(inherits(try(remos(x), silent = TRUE), "try-error"))
