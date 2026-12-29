require(vegsoup)

quiet <- function (expr) {
	capture.output(r <- suppressWarnings(suppressMessages(expr)))
	return(invisible(r))
}
fails <- function (expr, pattern) {
	r <- tryCatch({ quiet(expr); "" }, error = conditionMessage)
	if (!grepl(pattern, r)) stop("expected an error about ", pattern, ", got: ", r)
}
pdf(NULL)

data(windsfeld)
data(barmstein)
x <- windsfeld
k <- 8
o <- quiet(OptimStride(x, k = k, method = c("ward", "pam", "flexible")))

#	compare with fisher.test of package stats
pa <- as.logical(x) > 0
p <- partitioning(VegsoupPartition(x, k = 4, method = "pam"))
faithful <- function (alternative, threshold) {
	sapply(1:4, function (i) sum(apply(pa, 2, function (s) {
		fisher.test(table(factor(s, c(TRUE, FALSE)), factor(p == i, c(TRUE, FALSE))),
			alternative = alternative)$p.value < threshold
	})))
}
stopifnot(all(stride(o, "pam")[[1]][[4]] == faithful("greater", 1e-3)))
o2 <- quiet(OptimStride(x, k = 4, method = "pam", alternative = "two.sided", ft.threshold = 0.01))
stopifnot(all(stride(o2)[[1]][[4]] == faithful("two.sided", 0.01)))

#	OptimClass follows from faithful species
stopifnot(
	identical(dim(optimclass1(o)), c(3L, 8L)),
	optimclass1(o)["pam", 4] == sum(faithful("greater", 1e-3)),
	optimclass2(o, 20)["pam", 4] == sum(faithful("greater", 1e-3) >= 20))

#	another threshold gives the same result as another run
o3 <- quiet(OptimStride(x, k = k, method = c("ward", "pam", "flexible"), ft.threshold = 1e-5))
o4 <- o
threshold(o4) <- 1e-5
stopifnot(threshold(o4) == 1e-5,
	identical(stride(o3), stride(o4)),
	identical(optimclass1(o, ft.threshold = 1e-5), optimclass1(o3)),
	identical(optimclass2(o, 5, ft.threshold = 1e-5), optimclass2(o3, 5)),
	!identical(optimclass1(o), optimclass1(o3)))
fails(threshold(o4) <- 0, "greater than 0")
fails(OptimStride(x, k = 3, method = "ward", ft.threshold = c(0.1, 0.01)), "single number")

#	parallel computation, arguments for mclapply and VegsoupPartition
if (.Platform$OS.type != "windows") {
	f <- quiet(OptimStride(x, k = k, method = c("ward", "pam", "flexible"), fast = TRUE, mc.cores = 2))
	stopifnot(identical(stride(f), stride(o)))
	#	errors in child processes
	bad <- function (Xd, X, k) if (k == 3) stop("no way") else rep(1:k, length.out = nrow(X))
	fails(OptimStride(x, k = 4, method = bad, fast = TRUE, mc.cores = 2), "no way")
}

#	small numbers of partitions
for (i in 2:3) {
	s <- quiet(OptimStride(x, k = i, method = "ward"))
	quiet(show(s))
	for (j in 1:4) plot(s, mode = j)
}
stopifnot(getK(quiet(OptimStride(barmstein, k = 6, method = "pam"))) == 5)
fails(OptimStride(x, k = 1), "at least 2")
fails(OptimStride(x, k = 3, method = "nix"), "should be one of")

#	peaks is always a list, also for the same number of peaks
stopifnot(is.list(peaks(o)), identical(names(peaks(o)), method(o)),
	is.list(peaks(quiet(OptimStride(x, k = k, method = "ward")))))
y <- o
y@optimstride$indicators$ward <- as.list(c(0, 3, 1, 1, 5, 5, 2, 9))
stopifnot(all(peaks(y)$ward == c(2, 6)))

#	no faithful species
z <- quiet(OptimStride(barmstein, k = 5, method = c("ward", "pam"), ft.threshold = 1e-12))
quiet(show(z))
for (j in 1:4) plot(z, mode = j)

#	functions
average <- function (Xd, X, k) cutree(hclust(Xd, "average"), k)
f <- quiet(OptimStride(x, k = 5, method = average))
stopifnot(method(f) == "average")
f <- quiet(OptimStride(x, k = 5, method = list("ward", upgma = average)))
stopifnot(identical(method(f), c("ward", "upgma")),
	all(partitioning(VegsoupPartition(f, k = 4, method = "upgma")) ==
		partitioning(VegsoupPartition(x, k = 4, method = average))))
fails(OptimStride(x, k = 5, method = list("ward", average)), "need names")
#	plots that were dropped
drop <- function (Xd, X, k) {
	r <- rep(1:k, length.out = nrow(X))
	names(r) <- rownames(X)
	r[-1]
}
f <- quiet(OptimStride(x, k = 4, method = drop))
stopifnot(nrow(quiet(VegsoupPartition(f, k = 3, method = "drop"))) == nrow(x) - 1)

#	arguments of methods can be variables
m <- 1.5
stopifnot(identical(
	partitioning(VegsoupPartition(x, k = 3, method = "fanny", memb.exp = 1.5)),
	partitioning(VegsoupPartition(x, k = 3, method = "fanny", memb.exp = m))))
quiet(OptimStride(x, k = 3, method = "fanny", memb.exp = m))

#	partitions of random methods are found again
set.seed(1)
r <- quiet(OptimStride(x, k = 6, method = c("kmeans", "ward")))
for (i in 2:6) {
	P <- VegsoupPartition(r, k = i, method = "kmeans")
	stopifnot(class(P) == "VegsoupPartition", getK(P) == i,
		sum(FisherTest(P) < threshold(r)) == optimclass1(r)["kmeans", i])
}
#	but only if data are the same
stopifnot(getK(VegsoupPartition(r[1:50, ], k = 3, method = "kmeans")) == 3)
fails(optimclass1(r[1:50, ], ft.threshold = 0.05), "changed")

#	best number of partitions
P <- quiet(VegsoupPartition(o, method = "pam"))
stopifnot(getK(P) == which.max(o)["pam"])
P <- quiet(VegsoupPartition(o))
stopifnot(sum(FisherTest(P) < threshold(o)) == max(optimclass1(o)))

#	objects of earlier versions have no partitions
e <- o
e@optimstride$partitionings <- NULL
plot(e)
stopifnot(identical(optimclass1(e), optimclass1(o)), getK(VegsoupPartition(e, k = 3, method = "pam")) == 3)
fails(threshold(e) <- 0.01, "run OptimStride")

#	plots
stopifnot(
	identical(plot(o, method = "pam"), optimclass1(o)["pam", , drop = FALSE]),
	identical(plot(o, mode = 2, method = c("pam", "ward")), optimclass2(o)[c("pam", "ward"), ]),
	identical(plot(o, ft.threshold = 1e-5), optimclass1(o3)),
	identical(plot(o, mode = 3, xlab = "k", main = "", sub = ""), stride(o)))
r <- plot(o, mode = 4, ft.threshold = c(1e-3, 1e-5), method = "pam")
stopifnot(all(r$pam[1, ] == optimclass1(o)["pam", ]), all(r$pam[2, ] == optimclass1(o3)["pam", ]))
plot(o, xlab = "k", ylab = "", ylim = c(0, 200), sub = "", main = "a", col = 1:3, lty = 1)
stopifnot(all(par("mfrow") == 1))
fails(plot(o, mode = 5), "mode")
