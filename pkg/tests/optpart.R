#	tests for functions taken from package optpart, where these did not work

require(vegsoup)

data(barmstein)
data(windsfeld)

#	disdiam returns cluster sizes and a weighted mean
x <- VegsoupPartition(windsfeld, k = 4)
r <- disdiam(x)
n <- as.vector(table(partitioning(x)))
stopifnot(r$diameters$N == n)
i <- n > 1
stopifnot(all.equal(r$mean, weighted.mean(r$diameters$diameter[i], n[i])))

#	sum of the maximum indicator values of all species, the criterion of optindval
criterion <- function (x, p) {
	x <- as.matrix(x)
	n <- as.vector(table(p))
	abu <- rowsum(x, p) / n
	frq <- rowsum((x > 0) * 1, p) / n
	sum(apply(sweep(abu, 2, colSums(abu), "/") * frq, 2, max))
}

#	the best of all possible reassignments of a single plot, in plain R
best <- function (x, p, minsiz) {
	r <- criterion(x, p)
	k <- max(p)
	b <- p
	for (i in seq_along(p)) {
		if (sum(p == p[i]) <= minsiz) next
		for (j in setdiff(seq_len(k), p[i])) {
			q <- p
			q[i] <- j
			s <- criterion(x, q)
			if (s > r + 1e-9) {
				r <- s
				b <- q
			}
		}
	}
	return(b)
}

#	each iteration carries out the best move, until there is none
#	Euclidean distances give two clusters of three plots, the default a singleton
vegdist(barmstein) <- "euclidean"
x <- VegsoupPartition(barmstein, k = 2)
p <- partitioning(x)
stopifnot(partitioning(optindval(x, maxitr = 1, minsiz = 1)) == best(x, p, 1))
repeat {
	q <- best(x, p, 1)
	if (all(q == p)) break
	p <- q
}
o <- optindval(x, minsiz = 1)
stopifnot(partitioning(o) == p)
stopifnot(any(partitioning(o) != partitioning(x)))

#	indicator values increase, clusters do not get smaller than minsiz
x <- VegsoupPartition(windsfeld, k = 3)
o <- optindval(x, maxitr = 10)
stopifnot(criterion(o, partitioning(o)) > criterion(x, partitioning(x)))
stopifnot(table(partitioning(o)) >= pmin(5, table(partitioning(x))))

#	the same for more clusters and cover values with decimals, optindval starts
#	from any partition, species without occurrences are ignored
x <- as.matrix(windsfeld)[c(1:12, 40:51, 80:91), ]
x <- x[, colSums(x) > 0]
x <- x[, seq(1, ncol(x), by = 3)] / 7
f <- vegsoup:::.optindval
for (k in 2:5) {
	p <- rep(seq_len(k), length.out = nrow(x))
	q <- p
	for (n in 1:3) q <- best(x, q, 2)
	o <- f(x, p, maxitr = 3, minsiz = 2)
	stopifnot(o$clustering == q, any(q != p))
	e <- f(cbind(x, 0), p, maxitr = 3, minsiz = 2)
	stopifnot(identical(e, o))
	#	sums has the criterion before each iteration
	o <- f(x, p, minsiz = 2)
	stopifnot(all.equal(o$sums[1], criterion(x, p)))
	stopifnot(all.equal(o$sums[o$numitr], criterion(x, o$clustering)))
}
#	clusters never become empty
stopifnot(length(unique(f(x, p, minsiz = 0)$clustering)) == 5)

#	sum of silhouette widths, the criterion of optsil, in plain R
#	differs from cluster::silhouette for clusters of a single plot
criterion <- function (d, p) {
	s <- 1 - as.matrix(d)
	diag(s) <- NA
	k <- max(p)
	m <- sapply(seq_len(k), function (j) {
		rowMeans(s[, p == j, drop = FALSE], na.rm = TRUE)
	})
	m[is.nan(m)] <- 0
	i <- cbind(seq_along(p), p)
	a <- 1 - m[i]
	m[i] <- 0
	b <- 1 - apply(m, 1, max)
	r <- (b - a) / pmax(a, b)
	r[b == 1] <- 0
	return(sum(r))
}

#	the best of all possible reassignments of a single plot
best <- function (d, p) {
	r <- criterion(d, p)
	b <- p
	for (i in seq_along(p)) {
		for (j in setdiff(seq_len(max(p)), p[i])) {
			q <- p
			q[i] <- j
			s <- criterion(d, q)
			if (s > r + 1e-10) {
				r <- s
				b <- q
			}
		}
	}
	return(b)
}

#	each iteration of optsil carries out the best move, until there is none
x <- windsfeld[c(1:15, 40:54, 80:94), ]
vegdist(x) <- "bray"
d <- as.dist(x)
f <- vegsoup:::.optsil
for (k in 2:4) {
	p <- rep(seq_len(k), length.out = nrow(x))
	stopifnot(f(p, d, maxitr = 1)$clustering == best(d, p))
	n <- 0
	q <- p
	repeat {
		b <- best(d, q)
		if (all(b == q)) break
		q <- b
		n <- n + 1
	}
	o <- f(p, d)
	stopifnot(n > 0, o$numitr == n)
	stopifnot(o$clustering == as.integer(factor(q)))
	stopifnot(all.equal(o$sils[n], criterion(d, q) / nrow(x)))
}
x <- VegsoupPartition(x, k = 3, method = "flexible")
o <- optsil(x)
stopifnot(identical(names(partitioning(o)), rownames(x)))
stopifnot(criterion(d, partitioning(o)) >= criterion(d, partitioning(x)))
