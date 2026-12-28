#	cumulative abundance profiles, decostand(x) <- "cap"
library(vegsoup)

message.of <- function (x) tryCatch({ x; "" }, warning = conditionMessage)

data(windsfeld)
x <- windsfeld

#	layers must be ordered from the lowest to the uppermost
y <- x
decostand(y) <- "cap"
stopifnot(grepl("layers(x) <- c(\"ml\", \"hl\", \"sl\", \"tl2\", \"tl1\")",
	message.of(as.numeric(y)), fixed = TRUE))
layers(x) <- c("ml", "hl", "sl", "tl2", "tl1")
y <- x
decostand(y) <- "cap"
stopifnot(message.of(as.numeric(y)) == "")

#	other names are not tested
z <- layers(x, collapse = c("a", "b", "c", "e", "d"))
layers(z) <- c("e", "d", "c", "b", "a")
decostand(z) <- "cap"
stopifnot(message.of(as.numeric(z)) == "")

#	the same as function CAP of package vegclust for observed layers
a <- as.array(x)
s <- lapply(rownames(x), function (i) a[i, , ])
class(s) <- c("stratifiedvegdata", "list")
s <- vegclust::CAP(s)
m <- as.numeric(x)
n <- as.numeric(y)
stopifnot(identical(dimnames(m), dimnames(n)), identical(m > 0, n > 0))
for (i in seq_len(nrow(x))) {
	p <- s[[i]]
	p <- setNames(as.vector(p), as.vector(outer(rownames(p), colnames(p), paste, sep = "@")))
	j <- colnames(x)[m[i, ] > 0]
	stopifnot(all.equal(n[i, j], p[j]))
}
#	there are species in more than one layer
stopifnot(any(n > m), all(n >= m))

#	occurrences don't change
stopifnot(identical(as.logical(x), as.logical(y)))

#	further methods are applied afterwards
z <- x
decostand(z) <- c("cap", "total")
stopifnot(all.equal(as.numeric(z), n / rowSums(n), check.attributes = FALSE))
