#	accuracy statistics

require(vegsoup)

fails <- function (x, pattern) {
	r <- try(x, silent = TRUE)
	inherits(r, "try-error") && grepl(pattern, r)
}

#	two groups worked out by hand: 40 and 45 of 100 plots are correct
a <- rep(1:2, each = 50)
b <- c(rep(1:2, c(40, 10)), rep(1:2, c(5, 45)))
r <- accuracy(a, b)
stopifnot(all.equal(r$accuracy, 0.85), all.equal(r$kappa, 0.7),
	all.equal(r$recall.predicted, c("1" = 0.8, "2" = 0.9)),
	all.equal(r$precision.predicted, c("1" = 40 / 45, "2" = 45 / 55)),
	all.equal(r$f1.predicted, c("1" = 80 / 95, "2" = 90 / 105)),
	all.equal(r$lambda.prediction, 0.7), all.equal(r$tau.classification, 0.7),
	all.equal(r$d.tau.classification, 7),
	#	was rounded to zero or inexact
	all.equal(r$p.tau.classification, pnorm(-7), tolerance = 1e-10))
stopifnot(identical(unname(unclass(r$confusion)[1:2, 1:2]), matrix(c(40L, 5L, 10L, 45L), 2)))

#	numbers are arbitrary
r <- accuracy(a, 3 - b)
stopifnot(all.equal(r$accuracy, 0.15))
m <- accuracy(a, 3 - b, match = TRUE)
stopifnot(all.equal(m$accuracy, 0.85), all.equal(m$kappa, 0.7),
	identical(m$match, c("1" = "2", "2" = "1")),
	is.na(m$p.lambda.prediction), is.na(m$p.tau.classification))

#	the match is the best one of all permutations
perm <- function (x) {
	if (length(x) < 2) return(list(x))
	do.call("c", lapply(seq_along(x), function (i) lapply(perm(x[-i]), function (y) c(x[i], y))))
}
set.seed(1)
for (i in 1:60) {
	d <- sample(1:5, 2, replace = TRUE)
	x <- matrix(rpois(prod(d), 3), d[1], d[2])
	y <- cbind(x, matrix(0, d[1], max(0, d[1] - d[2])))
	best <- max(vapply(perm(seq_len(ncol(y))), function (j) sum(y[cbind(seq_len(d[1]), j[seq_len(d[1])])]), 0))
	z <- vegsoup:::.assignment(x)
	stopifnot(length(z) == d[1], !anyDuplicated(z[!is.na(z)]), sum(!is.na(z)) == min(d))
	stopifnot(sum(x[cbind(seq_along(z), z)], na.rm = TRUE) == best)
}

#	largest overlap first is not the best match: 10 + 0 < 9 + 9
a <- rep(c("x", "y"), c(19, 9))
b <- rep(c("p", "q", "p"), c(10, 9, 9))
r <- accuracy(a, b, match = TRUE)
stopifnot(identical(r$match, c(x = "q", y = "p")), all.equal(r$accuracy, 18 / 28))
stopifnot(fails(accuracy(a, b), "no common names"))

#	different numbers of groups, one of them has no counterpart
a <- rep(c("x", "y", "z"), c(4, 4, 2))
b <- rep(c("p", "q"), c(5, 5))
r <- accuracy(a, b, match = TRUE)
stopifnot(identical(r$match, c(x = "p", y = "q", z = NA)), all.equal(r$accuracy, 0.7),
	r$recall.predicted["z"] == 0, is.na(r$precision.predicted["z"]), r$f1.predicted["z"] == 0)
r <- accuracy(b, a, match = TRUE)
stopifnot(identical(r$match, c(p = "x", q = "y")), all.equal(r$accuracy, 0.7),
	identical(dim(r$confusion), 2:3))
#	groups without common plots are not matched
r <- accuracy(c(1, 1, 2), c(1, 1, 1), match = TRUE)
stopifnot(identical(r$match, c("1" = "1", "2" = NA)))
r <- accuracy(c(1, 1, 1, 2), c(1, 2, 3, 3), match = TRUE)
stopifnot(r$accuracy == 0.5, sum(r$confusion) == 4)

#	objects
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 10, method = "flexible")
y <- VegsoupPartition(windsfeld, k = 10, method = "pam")
r <- accuracy(x, y)
q <- confusion(x, y)
stopifnot(all.equal(r$accuracy * 100, q$correct), all.equal(r$kappa, q$kappa),
	identical(r$confusion, q$confusion), is.null(r$match))
m <- accuracy(x, y, match = TRUE)
stopifnot(m$accuracy >= r$accuracy, m$kappa >= r$kappa)
#	the same groups with other numbers
z <- VegsoupPartition(windsfeld, clustering = 11 - partitioning(x))
r <- accuracy(x, z, match = TRUE)
stopifnot(r$accuracy == 1, r$kappa == 1, identical(unname(r$match), as.character(10:1)))
#	k differs
z <- VegsoupPartition(windsfeld, k = 6, method = "ward")
stopifnot(fails(accuracy(x, z), "Numbers of k differ"))
r <- accuracy(x, z, match = TRUE)
stopifnot(sum(is.na(r$match)) >= 4, all.equal(r$accuracy, accuracy(z, x, match = TRUE)$accuracy))
#	order of plots, vectors
i <- rev(seq_len(nrow(z)))
stopifnot(all.equal(accuracy(x, z[i, ], match = TRUE), r),
	all.equal(accuracy(x, partitioning(z)[i], match = TRUE), r))
v <- windsfeld$alliance
z <- VegsoupPartition(windsfeld, clustering = v)
stopifnot(accuracy(v, z)$accuracy == 1, accuracy(z, factor(v))$accuracy == 1)
stopifnot(all.equal(accuracy(v, x, match = TRUE), accuracy(z, x, match = TRUE)))

#	undefined for a single partition, was NaN or -Inf
x <- VegsoupPartition(windsfeld, k = 1)
r <- accuracy(x, x)
s <- unlist(r[c(4:9, 11)])
stopifnot(r$accuracy == 1, length(s) == 7, is.na(s), !is.nan(s))
r <- accuracy(x, y, match = TRUE)
stopifnot(is.na(r$lambda.prediction), is.na(r$tau.classification))

stopifnot(fails(accuracy(1:3, 1:4), "same plots"), fails(accuracy(windsfeld, x), "VegsoupPartition or vectors"),
	fails(accuracy(1:3, 1:3, match = NA), "TRUE or FALSE"))
