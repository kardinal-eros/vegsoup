#	total differential value according to Monteiro-Henriques (2025)

require(vegsoup)

f <- vegsoup:::.tdv
g <- vegsoup:::.opttdv

#	table 2 of the paper, species in rows
x <- c("110000000", "000001011", "001010000", "110001111",
	"011000000", "111111101", "101010100")
x <- sapply(strsplit(x, ""), as.integer)
p <- c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L, 3L)
stopifnot(round(f(x, p), 2) == c(1, 0.75, 0.67, 0.51, 0.25, 0, 0))
stopifnot(round(mean(f(x, p)), 2) == 0.45)

#	literal translation of the formula for a single species
diffval <- function (x, p) {
	k <- unique(p)
	occurs <- sapply(k, function (i) any(x[p == i] > 0))
	s <- sapply(k, function (i) {
		empty <- setdiff(k[!occurs], i)
		mean(x[p == i]) * sum(p %in% empty) / sum(p != i)
	})
	sum(s) / sum(occurs)
}
#	the best of all possible reassignments of a single plot, in plain R
best <- function (x, p, minsiz) {
	r <- mean(f(x, p))
	b <- p
	for (i in seq_along(p)) {
		if (sum(p == p[i]) <= minsiz) next
		for (j in setdiff(seq_len(max(p)), p[i])) {
			q <- p
			q[i] <- j
			s <- mean(f(x, q))
			if (s > r + 1e-10) {
				r <- s
				b <- q
			}
		}
	}
	return(b)
}

#	method for class VegsoupPartition
data(windsfeld)
x <- VegsoupPartition(windsfeld, k = 4)
m <- as.logical(x)
r <- tdv(x)
stopifnot(identical(names(r$diffval), colnames(x)))
stopifnot(all.equal(unname(r$diffval),
	unname(apply(m, 2, diffval, p = partitioning(x)))))
stopifnot(r$tdv == mean(r$diffval), r$tdv > 0, r$tdv < 1)
stopifnot((r$diffval == 0) == (r$partitions == getK(x)))

#	each iteration carries out the best move, until there is none
i <- c(1:12, 40:51, 80:91) # subset to save time
s <- m[i, ]
s <- s[, colSums(s) > 0]
for (minsiz in c(1, 5)) {
	p <- rep(1:3, length.out = nrow(s))
	stopifnot(g(s, p, maxitr = 1, minsiz = minsiz)$clustering == best(s, p, minsiz))
	n <- 0
	q <- p
	repeat {
		b <- best(s, q, minsiz)
		if (all(b == q)) break
		q <- b
		n <- n + 1
	}
	o <- g(s, p, minsiz = minsiz)
	stopifnot(n > 0, o$numitr == n, o$clustering == q)
	stopifnot(all.equal(o$tdv, mean(f(s, q))))
	stopifnot(tabulate(o$clustering) >= minsiz)
}

#	object is modified, but not the number of partitions
o <- opttdv(x)
stopifnot(validObject(o), getK(o) == getK(x))
stopifnot(identical(names(partitioning(o)), rownames(x)))
stopifnot(tdv(o)$tdv > r$tdv)
stopifnot(partitioning(opttdv(o)) == partitioning(o))
stopifnot(partitioning(opttdv(x, maxitr = 0)) == partitioning(x))

#	meaningless for a single partition
x <- VegsoupPartition(windsfeld, k = 1)
stopifnot(is.null(suppressMessages(tdv(x))))
stopifnot(inherits(try(opttdv(x), silent = TRUE), "try-error"))
stopifnot(inherits(try(opttdv(o, minsiz = 0), silent = TRUE), "try-error"))
