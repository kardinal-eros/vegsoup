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
