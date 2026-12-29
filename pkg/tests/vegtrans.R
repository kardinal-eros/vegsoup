#	transformation of cover values, sqrt(x), log1p(x), x^p and vegtrans(x)
library(vegsoup)

quiet <- function (x) suppressMessages(suppressWarnings(x))
eq <- function (a, b) isTRUE(all.equal(unclass(a), unclass(b), check.attributes = FALSE))
fails <- function (x) inherits(try(x, silent = TRUE), "try-error")

data(windsfeld)
x <- windsfeld
m <- as.numeric(x)

#	values, data sets saved before slot 'trans' existed are valid
stopifnot(is.null(vegtrans(x)))
stopifnot(eq(as.numeric(sqrt(x)), sqrt(m)), eq(as.numeric(log1p(x)), log1p(m)))
stopifnot(eq(as.numeric(x^0.3), m^0.3), eq(as.numeric(x^0), (m > 0) * 1))
stopifnot(identical(dimnames(as.numeric(sqrt(x))), dimnames(m)))
stopifnot(eq(as.dist(sqrt(x)), vegan::vegdist(sqrt(m), "bray")))
stopifnot(eq(as.numeric(log1p(sqrt(x))), log1p(sqrt(m))), eq(as.numeric(sqrt(log1p(x))), sqrt(log1p(m))))

#	data are not changed
stopifnot(identical(as.character(sqrt(x)), as.character(x)), identical(as.logical(sqrt(x)), as.logical(x)))
stopifnot(identical(coverscale(sqrt(x)), coverscale(x)))

#	steps
stopifnot(identical(vegtrans(sqrt(x)), "sqrt"), identical(vegtrans(x^0.5), "sqrt"))
stopifnot(identical(vegtrans(sqrt(sqrt(x))), "^0.25"), is.null(vegtrans(sqrt(x)^2)))
stopifnot(identical(vegtrans(sqrt(log1p(x))), c("log1p", "sqrt")))
y <- sqrt(x)
vegtrans(y) <- "sqrt"
stopifnot(identical(vegtrans(y), "sqrt"))
vegtrans(y) <- NULL
stopifnot(is.null(vegtrans(y)), eq(as.numeric(y), m))
stopifnot(fails(x^-1), fails(x^NA_real_), fails(x^(1:2)), fails(vegtrans(y) <- "log"), fails(cos(x)))
stopifnot(any(grepl("vegtrans.*sqrt", capture.output(show(sqrt(x))))), !any(grepl("vegtrans", capture.output(show(x)))))

#	order: cap, transformation, standardization, both are independent properties
y <- sqrt(x); decostand(y) <- "normalize"
z <- x; decostand(z) <- "hellinger"
stopifnot(identical(vegtrans(y), "sqrt"), eq(as.numeric(y), as.numeric(z)))
decostand(y) <- NULL
stopifnot(identical(vegtrans(y), "sqrt"))
z <- x; decostand(z) <- "cap"
stopifnot(eq(as.numeric(sqrt(z)), sqrt(as.numeric(z))), identical(decostand(sqrt(z)), "cap"))

#	"wisconsin" can be combined with other methods
w <- vegan::wisconsin
z <- x; decostand(z) <- "wisconsin"
stopifnot(eq(as.numeric(z), w(m)), eq(as.numeric(sqrt(z)), w(sqrt(m))))
decostand(z) <- c("pa", "wisconsin")
stopifnot(eq(as.numeric(z), w((m > 0) * 1)))

#	partitions are recomputed
p <- VegsoupPartition(x, k = 4)
q <- quiet(sqrt(p))
stopifnot(inherits(q, "VegsoupPartition"),
	identical(partitioning(q), partitioning(VegsoupPartition(sqrt(x), k = 4))),
	!identical(partitioning(q), partitioning(p)))
q <- quiet(sqrt(VegsoupPartition(x, clustering = partitioning(p))))
stopifnot(all(partitioning(q) == partitioning(p)))
f <- quiet(fidelity(p, verbose = FALSE))
stopifnot(!inherits(quiet(sqrt(f)), "VegsoupPartitionFidelity"))

#	methods for covers ignore standardization and transformation, partitions are retained
for (q in list(quiet(sqrt(p)), quiet({q <- p; decostand(q) <- "pa"; q}))) {
	r <- VegsoupPartition(x, clustering = partitioning(q))
	stopifnot(identical(unname(quiet(quantile(q, coverscale = TRUE))), unname(quantile(r, coverscale = TRUE))))
	stopifnot(identical(unname(quiet(vegsoup:::Fivenum(q, recode = TRUE))), unname(vegsoup:::Fivenum(r, recode = TRUE))))
}
stopifnot(identical(abundant(sqrt(x)), abundant(x)))
a <- quiet(fidelity(sqrt(p), method = "TCR", verbose = FALSE))
b <- quiet(fidelity(VegsoupPartition(x, clustering = partitioning(quiet(sqrt(p)))), method = "TCR", verbose = FALSE))
stopifnot(eq(getStat(a), getStat(b)))

#	type "wildi" uses the square root by default
stopifnot(identical(quiet(outlier(x, type = "wildi")), quiet(outlier(sqrt(x), type = "wildi"))))

#	other methods retain the transformation
a <- sqrt(x)[1:50, ]; b <- sqrt(x)[51:101, ]
stopifnot(identical(vegtrans(a), "sqrt"), identical(vegtrans(bind(a, b)), "sqrt"))
stopifnot(is.null(vegtrans(quiet(bind(a, x[51:101, ])))))
stopifnot(identical(vegtrans(bind(VegsoupPartition(a, k = 2), VegsoupPartition(b, k = 2))), "sqrt"))

#	settings of the partitioning apply to new data
q <- VegsoupPartition(a, k = 3)
r <- predict(q, x[51:101, ])
stopifnot(identical(r, predict(q, b)), !identical(r, predict(VegsoupPartition(x[1:50, ], clustering = partitioning(q)), b)))
stopifnot(identical(vegtrans(quiet(predict(q, x[51:101, ], type = "partition"))), "sqrt"))
