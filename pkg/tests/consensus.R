#	joint partition of several methods and settings

require(vegsoup)

x <- simsoup(50, 120, k = 3, separation = 0.5, seed = 1)
M <- c("ward", "flexible", "pam")

#	agreement and joint partition in plain R
r <- consensus(x, k = 5, method = M, nitr = 19, seed = 1)
stopifnot(r$k == 3, r$limit >= 3, r$agreement$k == 2:5)
stopifnot(rand(r$partitioning[, 3], x) > 0.9)
stopifnot(nrow(r$members) == 12, ncol(r$within) == 1, is.na(r$between))
for (k in 2:5) {
	P <- r$partitions[[as.character(k)]]
	a <- combn(ncol(P), 2, function (i) rand(P[, i[1]], P[, i[2]]))
	stopifnot(all.equal(r$agreement$agreement[k - 1], mean(a)))
	b <- apply(P, 2, rand, r$partitioning[, k])
	stopifnot(all.equal(r$rand[, k - 1], b))
	stopifnot(length(unique(r$partitioning[, k])) == k)
}
#	members are the partitions of the functions called one by one
p <- VegsoupPartition(x, k = 4, method = "flexible")
f <- list(none = identity, optsil = optsil, remos = remos, optpred = optpred)
for (i in names(f)) {
	j <- which(r$members$method == "flexible" & r$members$optimize == i)
	stopifnot(rand(r$partitions[["4"]][, j], suppressMessages(f[[i]](p))) == 1)
}

#	reproducible, settings of x are the default
stopifnot(identical(r, consensus(x, k = 5, method = M, nitr = 19, seed = 1)))
y <- as(x, "Vegsoup")
decostand(y) <- c("max", "total")
vegtrans(y) <- "sqrt"
s <- consensus(y, k = 3, method = M, nitr = 0)
stopifnot(colnames(s$within) == "sqrt, max total, bray", is.na(s$limit))
s <- consensus(y, k = 3, method = M, nitr = 0, decostand = c("max", "total"))
stopifnot(ncol(s$within) == 2)

#	several settings, those with the same dissimilarities only once
s <- consensus(x, k = 4, method = M, nitr = 0, vegtrans = list(NULL, "sqrt", "^0"),
	decostand = c("none", "pa"))
stopifnot(colnames(s$within) == c("bray", "sqrt, bray", "^0, bray"))
stopifnot(!is.na(s$between), !is.na(s$within))
P <- s$partitions[["3"]]
i <- s$members$setting == "sqrt, bray"
a <- combn(which(i), 2, function (i) rand(P[, i[1]], P[, i[2]]))
stopifnot(all.equal(s$within["3", "sqrt, bray"], mean(a)))
y <- x
suppressMessages(vegtrans(y) <- "sqrt")
j <- which(i & s$members$method == "pam" & s$members$optimize == "optsil")
stopifnot(rand(P[, j], optsil(VegsoupPartition(y, k = 3, method = "pam"))) == 1)

#	output
print(r)
print(s)
print(summary(s, k = 3))
plot(r)
plot(s)

#	no groups
z <- consensus(simsoup(50, 100, k = 1, seed = 1), k = 4, method = M, nitr = 19, seed = 1)
stopifnot(z$k == 1, z$limit == 1)
print(z)

#	all methods and other dissimilarities
s <- consensus(x, k = 3, nitr = 0, optimize = "none", decostand = "hellinger",
	vegdist = c("euclidean", "bray"), seed = 1)
stopifnot(nrow(s$members) == 18, !is.na(s$partitions[["3"]]))

error <- function (...) inherits(try(consensus(...), silent = TRUE), "try-error")
stopifnot(error(x, k = 1), error(x, method = "foo"), error(x, k = 3, vegdist = "foo"),
	error(x, k = 3, vegtrans = "foo"), error(x, k = 3, vegdist = "none"),
	error(x, k = 3, method = "ward", optimize = "none"))
