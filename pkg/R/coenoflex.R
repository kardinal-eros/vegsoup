#	package coenoflex is missing from CRAN since Summer 2014
#	gaussian species response and poisson counts, as coenocline() of
#	package coenocliner by Gavin L. Simpson, results are the same

coenoflex <- function (i = 30, j = 20, gradients = 2, seed = NULL, ...) {
	if (!any(gradients == 1:2)) stop("gradients must be 1 or 2", call. = FALSE)
	if (!is.null(seed)) set.seed(seed)

	#	taken from coenocliner vignette page 9
	N <- i # number of plots
	M <- j # number of species
	
	# first gradient
	min1 <- 0
	max1 <- 1
	loc1 <- seq(min1, max1, length = N)[sample(1:N, N)] # shuffle
	opt1 <- runif(M, min = min1, max = max1)
	tol1 <- rep(0.25, M)
	h <- ceiling(rlnorm(M, meanlog = 3)) # mimic percentages
	h <- ceiling(h / max(h) * 100)

	# second gradient
	min2 <- 0
	max2 <- 1
	loc2 <- seq(min2, max2, length = N)[sample(1:N, N)]
	opt2 <- runif(M, min = min2, max = max2)
	tol2 <- ceiling(runif(M, min = 0.15, max = 0.85))
		
	#	expected abundance, plots in rows
	d <- (outer(loc1, opt1, "-") / rep(tol1, each = N))^2
	locs <- loc1
	if (gradients == 2) {
		d <- d + (outer(loc2, opt2, "-") / rep(tol2, each = N))^2
		locs <- cbind(x = loc1, y = loc2)
	}
	mu <- rep(h, each = N) * exp(-d / 2)

	r <- structure(matrix(rpois(N * M, lambda = mu), nrow = N),
		locations = locs, expectation = FALSE,
		class = c("coenocline", "matrix"))
	r <- as(r, "Vegsoup")
			
	return(r)		
}
