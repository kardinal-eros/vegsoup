#	leave-one-out prediction of species lists

require(vegsoup)

f <- vegsoup:::.optpred

#	the criterion in plain R, each plot is left out in turn
#	x: presence/absence matrix, p: partitions, a: shrinkage
criterion <- function (x, p, a) {
	n <- nrow(x)
	r <- sapply(seq_len(n), function (i) {
		y <- x[-i, , drop = FALSE]
		q <- (colSums(y) + 0.5) / n
		y <- y[p[-i] == p[i], , drop = FALSE]
		q <- (colSums(y) + a * q) / (nrow(y) + a)
		sum(log(ifelse(x[i, ], q, 1 - q)))
	})
	return(sum(r))
}
grid <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 40, 100)

data(windsfeld)
x <- windsfeld[c(1:12, 40:51, 80:91), ]
m <- as.logical(x)
p <- rep(1:3, length.out = nrow(m))

#	score and shrinkage before and after optimisation
r <- f(m, p, maxitr = 0)
s <- sapply(grid, function (a) criterion(m, p, a))
stopifnot(r$clustering == p, r$numitr == 0, r$start == r$score)
stopifnot(all.equal(r$score, max(s)), r$shrink == grid[which.max(s)])
o <- f(m, p)
s <- sapply(grid, function (a) criterion(m, o$clustering, a))
stopifnot(all.equal(o$score, max(s)), o$shrink == grid[which.max(s)])
stopifnot(o$start == r$start, o$score > o$start, o$numitr > 0)

#	no reassignment of a single plot is better
for (i in seq_along(p)) {
	for (j in setdiff(1:3, o$clustering[i])) {
		q <- o$clustering
		q[i] <- j
		stopifnot(criterion(m, q, o$shrink) <= o$score + 1e-6)
	}
}
stopifnot(f(m, o$clustering)$clustering == o$clustering)

#	distinct groups are found again, also if species occur in all or no plots
set.seed(1)
g <- rep(1:3, c(20, 12, 8))
y <- sapply(1:60, function (i) runif(40) < ifelse(g == i %% 3 + 1, 0.8, 0.1))
y <- cbind(y, TRUE, FALSE)
q <- g
i <- c(1:4, 21:23, 33:34)
q[i] <- q[i] %% 3 + 1
stopifnot(f(y, q)$clustering == g)

#	clusters of a single plot have a finite score
r <- f(m, c(1L, 2L, rep(3L, nrow(m) - 2)), maxitr = 0)
stopifnot(is.finite(r$score))

#	method for class VegsoupPartition
x <- VegsoupPartition(windsfeld, k = 5)
o <- optpred(x)
stopifnot(validObject(o), getK(o) == length(unique(partitioning(o))))
stopifnot(identical(names(partitioning(o)), rownames(x)))
stopifnot(any(partitioning(o) != partitioning(x)))
stopifnot(partitioning(optpred(o)) == partitioning(o))
stopifnot(partitioning(optpred(x, maxitr = 0)) == partitioning(x))

#	partitions may be dissolved
y <- VegsoupPartition(windsfeld, clustering = c(1, rep(2:3, each = 50)))
o <- optpred(y)
stopifnot(getK(o) == length(unique(partitioning(o))))
stopifnot(sort(unique(partitioning(o))) == seq_len(getK(o)))

#	meaningless for a single partition
x <- VegsoupPartition(windsfeld, k = 1)
stopifnot(inherits(try(optpred(x), silent = TRUE), "try-error"))

#	marginal likelihood of a beta-binomial model, in plain R
marginal <- function (x, p, a) {
	q <- (colSums(x) + 0.5) / (nrow(x) + 1)
	r <- sapply(split(seq_len(nrow(x)), p), function (i) {
		y <- colSums(x[i, , drop = FALSE])
		sum(lbeta(y + a * q, length(i) - y + a * (1 - q)) - lbeta(a * q, a * (1 - q)))
	})
	return(sum(r))
}
b <- function (...) f(..., criterion = "betabinomial")
for (i in 0:1) {
	r <- b(m, p, maxitr = 100 * i)
	s <- sapply(grid, function (a) marginal(m, r$clustering, a))
	stopifnot(all.equal(r$score, max(s)), r$shrink == grid[which.max(s)])
}
stopifnot(r$score > r$start)
for (i in seq_along(p)) {
	for (j in setdiff(1:3, r$clustering[i])) {
		q <- r$clustering
		q[i] <- j
		stopifnot(marginal(m, q, r$shrink) <= r$score + 1e-6)
	}
}
#	species in all or no plots, clusters of a single plot
q <- g
i <- c(1:4, 21:23, 33:34)
q[i] <- q[i] %% 3 + 1
stopifnot(b(y <- cbind(sapply(1:60, function (i) g == i %% 3 + 1), TRUE, FALSE), q)$clustering == g)
stopifnot(is.finite(b(m, c(1L, 2L, rep(3L, nrow(m) - 2)), maxitr = 0)$score))

#	argument criterion, also with random starts and location
x <- VegsoupPartition(windsfeld, k = 5)
o <- optpred(x, criterion = "betabinomial")
stopifnot(validObject(o), any(partitioning(o) != partitioning(optpred(x))))
stopifnot(identical(partitioning(optpred(x)), partitioning(optpred(x, criterion = "loo"))))
score <- function (x) b(as.logical(x), as.integer(partitioning(x)), maxitr = 0)$score
stopifnot(score(optpred(x, nstart = 5, seed = 1, criterion = "betabinomial")) >= score(o) - 1e-6)
stopifnot(validObject(optpred(x, weight = 3, range = 0.2, criterion = "betabinomial")))
stopifnot(inherits(try(optpred(x, criterion = "other"), silent = TRUE), "try-error"))

#	criteria for comparison, in plain R
#	x: number of plots with a species, n: number of plots of a cluster
plain <- list(
	ml = function (x, n) sum(ifelse(x > 0, x * log(x / n), 0), ifelse(x < n, (n - x) * log(1 - x / n), 0)),
	sc = function (x, n) sum(lbeta(x + 0.5, n - x + 0.5) - lbeta(0.5, 0.5)),
	gkv = function (x, n) lfactorial(n) + sum(lbeta(x + 1, n - x + 1)),
	gower = function (x, n) sum(pmax(x, n - x)))
for (h in names(plain)) {
	total <- function (p) sum(sapply(split(seq_along(p), p), function (i) plain[[h]](colSums(m[i, , drop = FALSE]), length(i))))
	r <- f(m, p, criterion = h)
	q <- r$clustering
	stopifnot(all.equal(r$start, total(p)), all.equal(r$score, total(q)), r$score > r$start, r$shrink == 0)
	#	no reassignment of a single plot is better, clusters may be empty
	for (i in seq_along(q)) for (j in setdiff(1:3, q[i])) {
		z <- q
		z[i] <- j
		stopifnot(total(z) <= r$score + 1e-6)
	}
	#	clusters of a single plot, and the method for class VegsoupPartition
	stopifnot(is.finite(f(m, c(1L, 2L, rep(3L, nrow(m) - 2)), maxitr = 0, criterion = h)$score))
	o <- suppressMessages(optpred(x, criterion = h, verbose = TRUE))
	stopifnot(validObject(o), getK(o) == length(unique(partitioning(o))))
	stopifnot(validObject(suppressMessages(optpred(x, nstart = 3, seed = 1, criterion = h))))
}
