#	simulated data along gradients

require(vegsoup)

#	same results as with function coenocline() of package coenocliner
f <- function (x) c(nrow(species(x)), sum(as.numeric(species(x)$cov)))
x <- coenoflex(seed = 1)
stopifnot(all.equal(f(x), c(505, 7580.5)), names(x) == c("gradient1", "gradient2"))
x <- coenoflex(25, 40, gradients = 1, seed = 1)
stopifnot(all.equal(f(x), c(821, 9088)), names(x) == "gradient1")
stopifnot(inherits(try(coenoflex(gradients = 3), silent = TRUE), "try-error"))

#	coerce objects of class coenocline
m <- matrix(c(3, 0, 1, 0, 2, 5), nrow = 3)
x <- structure(m, locations = 1:3, expectation = FALSE, class = c("coenocline", "matrix"))
x <- as(x, "Vegsoup")
stopifnot(dim(x) == c(3, 2), as.numeric(x) == m, x$gradient1 == 1:3)
