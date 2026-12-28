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
