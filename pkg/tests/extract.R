#	subsetting of objects, plots can be permuted, species are not

suppressMessages(require(vegsoup))

data(windsfeld)
x <- windsfeld
X <- as.matrix(x)
p <- rownames(x)
s <- colnames(x)

set.seed(1)
i <- sample(nrow(x), 30)
j <- sample(ncol(x), 100)

r <- x[i, ]
stopifnot(identical(rownames(r), p[i]))
stopifnot(identical(rownames(sites(r)), p[i]))
stopifnot(identical(as.matrix(r), X[i, colnames(r)]))
stopifnot(identical(rownames(species(species(r))), as.character(seq_len(nrow(species(r))))))
stopifnot(validObject(species(r)))

#	all species that are present in the plots are kept
stopifnot(setequal(colnames(r), s[colSums(X[i, ] > 0) > 0]))

r <- x[i, j]
stopifnot(identical(as.matrix(r), X[rownames(r), colnames(r)]))
stopifnot(setequal(colnames(r), s[j][colSums(X[i, j] > 0) > 0]))

#	the same subset with other types of indices
stopifnot(identical(x[p[i], ], x[i, ]))
stopifnot(identical(x[seq_along(p) %in% i, ], x[sort(i), ]))
stopifnot(identical(x[-i, ], x[setdiff(seq_along(p), i), ]))
stopifnot(identical(x[, s[j]], x[, j]))

#	repeated plots are used only once
r <- suppressMessages(x[c(2, 2, 1), ])
stopifnot(identical(rownames(r), p[2:1]))

#	errors
err <- function (x) inherits(try(x, silent = TRUE), "try-error")
stopifnot(err(x[integer(0), ]), err(x["foo", ]), err(x[c(1, NA), ]), err(x[c(TRUE, FALSE), ]))
