#	Rand index

require(vegsoup)

#	Hubert & Arabie (1985), definition by pairs of plots
f <- function (a, b) {
	i <- combn(length(a), 2)
	x <- a[i[1, ]] == a[i[2, ]]
	y <- b[i[1, ]] == b[i[2, ]]
	e <- sum(x) * sum(y) / length(x)
	c(mean(x == y), (sum(x & y) - e) / ((sum(x) + sum(y)) / 2 - e))
}
set.seed(1)
for (i in 1:20) {
	a <- sample(1:3, 25, replace = TRUE)
	b <- ifelse(runif(25) < 0.5, a, sample(1:5, 25, replace = TRUE))
	stopifnot(all.equal(c(rand(a, b, adjusted = FALSE), rand(a, b)), f(a, b)))
	stopifnot(all.equal(rand(a, b), rand(b, a)))
}
#	about zero for random partitions
r <- replicate(500, rand(sample(1:4, 40, TRUE), sample(1:4, 40, TRUE)))
stopifnot(abs(mean(r)) < 0.02, any(r < 0))

#	numbers and labels of groups are irrelevant
stopifnot(rand(c(1, 1, 2, 3), c("b", "b", "c", "a")) == 1)
stopifnot(rand(factor(c("x", "x", "y")), c(2, 2, 1)) == 1)
#	a single group, each plot a group
stopifnot(rand(rep(1, 5), rep(2, 5)) == 1, rand(1:5, 5:1) == 1)
stopifnot(rand(rep(1, 5), 1:5) == 0, rand(rep(1, 5), 1:5, adjusted = FALSE) == 0)

#	objects
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 10, method = "flexible")
y <- VegsoupPartition(windsfeld, k = 8, method = "ward")
r <- rand(x, y)
stopifnot(all.equal(c(rand(x, y, adjusted = FALSE), r),
	f(partitioning(x), partitioning(y))))
stopifnot(rand(x, x) == 1, r > 0, r < 1)
#	plots are matched by name
i <- rev(seq_len(nrow(y)))
stopifnot(all.equal(rand(x, y[i, ]), r), all.equal(rand(x, partitioning(y)[i]), r))
#	vector without names, factor
v <- x$association.abbr
stopifnot(all.equal(rand(x, v), f(partitioning(x), as.character(v))[2]))
stopifnot(all.equal(rand(x, factor(v)), rand(v, x)))
p <- factor(partitioning(y))
stopifnot(all.equal(rand(x, p[i]), r))

#	errors
e <- function (...) inherits(try(rand(...), silent = TRUE), "try-error")
stopifnot(e(x, x[-1, ]), e(1:3, 1:4), e(1, 1), e(c(1, NA), 1:2), e(windsfeld, x),
	e(list(1, 2), 1:2), e(1:2, NULL), e(c(a = 1, b = 2), c(a = 1, c = 2)),
	e(1:3, 1:3, adjusted = NA))
