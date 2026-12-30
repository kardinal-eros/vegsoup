combine <- function (x, y, z) {

	stopifnot(inherits(x, "Vegsoup"))
	stopifnot(is.list(y))

	#	get slots (as class data.frame)
	X <- species(species(x))
	Z <- taxonomy(taxonomy(x))
	Y <- coverscale(x)

	#	retrieve missing argument z
	if (missing(z)) {
		z <- list(Z$abbr[ match(y[[ 2 ]], Z$taxon) ], y[[ 2 ]])
		if (is.na(z[[ 1 ]])) {
			stop(y[[ 2 ]], " not in data set, need argument z", call. = FALSE)
		}
	} else {
		stopifnot(is.list(z))
	}
	
	#	ensure names, if not given
	names(y) <- c("from", "to")
	names(z) <- c("abbr", "taxon")
	
	#	valid strings
	z$abbr <- make.names(z$abbr)
	
	#	test if "from" exits in object
	from <- unique(y$from)
	Z.from <- match(from, Z$taxon)
	if (any(is.na(Z.from)))
		stop(paste0(from[ is.na(Z.from) ], collapse = ", "), " not in data set")

	#	an existing taxon takes part, even if not given in "from"
	Z.from <- union(Z.from, which(Z$taxon == z$taxon))
	
	#	abbr must not belong to another taxon
	test <- setdiff(which(Z$abbr == z$abbr), Z.from)
	if (length(test) > 0) {
		stop("abbr ", z$abbr, " is already used for ", Z$taxon[ test ], call. = FALSE)
	}

	#	the species
	
	#	select subset of species to combine (c, Xc) or retain (r, Xr)
	Xi <- X$abbr %in% Z$abbr[ Z.from ]
	Xc <- X[  Xi, ]
	Xr <- X[ !Xi, ]
	
	#	keep original data, see uncombine()
	r <- c(.combined(x), list(list(
		abbr = z$abbr, taxon = z$taxon,
		species = Xc, taxonomy = Z[ Z.from, ])))
	
	#	assign new abbr in subset to combine
	Xc$abbr <- rep(z$abbr, nrow(Xc))
	
	#	sum duplicates, we might get values bigger than 100!
	test <- Xc[ , c("plot", "layer") ]
	test <- duplicated(test) | duplicated(test, fromLast = TRUE)
	if (any(test)) {
		Xs <- Xc[ test, ]
		#	convert original abundance scale to numeric to allow calculations
		if (is.ordinal(Y)) {
			Xs$cov <- Y@lims[ match(Xs$cov, Y@codes) ]
		} else {
			Xs$cov <- as.numeric(Xs$cov)
		}
		
		Xs <- aggregate(cov ~ plot + abbr + layer, data = Xs, FUN = "sum")

		#	counts and the like have no upper limit
		if (is.ordinal(Y) || Y@name == "percentage") {
			i <- Xs$cov > 100
			if (any(i)) {
				message("summed abundance bigger than 100 for plot(s) ",
					paste(unique(Xs$plot[ i ]), collapse = ", "))
			}
			Xs$cov <- pmin(Xs$cov, if (is.ordinal(Y)) max(Y@lims) else 100)
		}
		if (is.occurrence(Y)) Xs$cov[] <- 1
		
		#	back convert to original abundance scale if it was character,
		#	mean covers of classes are not unique, or not sorted, in some scales
		if (is.ordinal(Y)) {
			lims <- sort(unique(Y@lims))
			Xs$cov <- lims[ findInterval(Xs$cov, lims, left.open = TRUE) + 1 ]
			Xs$cov <- Y@codes[ match(Xs$cov, Y@lims) ]
		}
		Xc <- rbind(Xc[ !test, 1:4 ], Xs[ , 1:4 ])
	}

	#	merge subsets, plots keep their order
	X <- rbind(Xr[ , 1:4 ], Xc[ , 1:4 ])
	X <- X[ order(match(X$plot, rownames(x)), X$layer, X$abbr), ]

	#	the taxonomy
	Zc <- Z[ 0, ]
	Zc[ 1, ]$abbr <- z$abbr
	Zc[ 1, ]$taxon <- z$taxon
	#	an existing taxon keeps other variables
	test <- which(Z$taxon == z$taxon)
	if (length(test) > 0) {
		Zc <- Z[ test[ 1 ], ]
		Zc$abbr <- z$abbr
	}
	Z <- rbind(Z[ -Z.from, ], Zc)
	
	#	assign object slots
	x@species <- species(X)
	x@taxonomy <- taxonomy(Z)
	
	return(.setCombined(x, r))
}

#	records of combined taxa, stored in slot 'combined' of class Taxonomy in the
#	order of calls to combine(). Each is a list of:
#	abbr, taxon: the taxon others were combined to
#	species, taxonomy: original data of these taxa, layers, names of plots and
#	cover scale are kept up to date with the object
#	objects saved before version 0.3-36 lack the slot
".combined" <- function (x) {
	if (inherits(x, "Vegsoup")) x <- x@taxonomy
	if (.hasSlot(x, "combined")) x@combined else list()
}

#	assign records, and drop what is not in the object any more
".setCombined" <- function (x, value) {
	if (length(value) == 0 && length(.combined(x)) == 0) return(x)
	cell <- function (x, abbr = x$abbr) paste(x$plot, abbr, x$layer, sep = "\r")
	has <- cell(species(species(x)))
	#	taxa might be combined repeatedly
	for (i in rev(seq_along(value))) {
		X <- value[[ i ]]$species
		X <- X[ cell(X, rep(value[[ i ]]$abbr, nrow(X))) %in% has, ]
		has <- c(has, cell(X))
		value[[ i ]]$species <- X
	}
	n <- vapply(value, function (r) nrow(r$species), integer(1))
	x@taxonomy@combined <- value[ n > 0 ]
	return(x)
}

#	list combined taxa
combined <- function (x) {
	stopifnot(inherits(x, "Vegsoup"))
	r <- lapply(.combined(x), function (r) {
		Z <- r$taxonomy[ r$taxonomy$abbr %in% r$species$abbr, ]
		data.frame(taxon = r$taxon, abbr = r$abbr,
			from = Z$taxon, from.abbr = Z$abbr, stringsAsFactors = FALSE)
	})
	r <- do.call("rbind", c(list(data.frame(taxon = character(0), abbr = character(0),
		from = character(0), from.abbr = character(0), stringsAsFactors = FALSE)), r))
	#	bind() might give several records of the same taxa
	r <- unique(r)
	rownames(r) <- NULL
	return(r)
}

#	restore combined taxa
uncombine <- function (x, taxon) {
	stopifnot(inherits(x, "Vegsoup"))
	
	#	records might be out of date if slot species was changed directly
	x <- .setCombined(x, .combined(x))
	r <- .combined(x)
	to <- vapply(r, "[[", "", "taxon")
	if (missing(taxon)) {
		sel <- seq_along(r)
	} else {
		test <- setdiff(taxon, to)
		if (length(test) > 0) {
			stop("not a combined taxon: ", paste(test, collapse = ", "), call. = FALSE)
		}
		sel <- which(to %in% taxon)
	}
	if (length(sel) == 0) return(x)

	cell <- function (x, abbr = x$abbr) paste(x$plot, abbr, x$layer, sep = "\r")
	X <- species(species(x))[ , 1:4 ]
	Z <- taxonomy(taxonomy(x))
	#	the same abbr might stand for another taxon in the original data
	X$taxon <- Z$taxon[ match(X$abbr, Z$abbr) ]
	Zr <- Z

	#	the last one comes first
	for (i in rev(sel)) {
		ri <- r[[ i ]]
		R <- ri$species[ , 1:4 ]
		drop <- cell(R, ri$abbr)
		#	taxon was combined again
		test <- setdiff(drop, cell(X[ X$taxon == ri$taxon, ]))
		if (length(test) > 0) {
			j <- setdiff(seq_along(r)[ seq_along(r) > i ], sel)
			j <- j[ vapply(r[ j ], function (r) any(cell(r$species) %in% test), NA) ]
			stop(ri$taxon, " was combined to ", paste(unique(to[ j ]), collapse = ", "),
				", which needs to be restored too", call. = FALSE)
		}
		R$taxon <- ri$taxonomy$taxon[ match(R$abbr, ri$taxonomy$abbr) ]
		X <- rbind(X[ !cell(X) %in% drop, ], R)
		
		#	taxonomy might have lost variables, or obtained others
		Zi <- ri$taxonomy
		Zi[ setdiff(names(Z), names(Zi)) ] <- NA
		Zr <- rbind(Zr, Zi[ , names(Z) ])
	}
	
	#	conflicts with taxa added later on
	test <- unique(X[ , c("abbr", "taxon") ])
	test <- test$taxon[ test$abbr %in% test$abbr[ duplicated(test$abbr) ] ]
	if (length(test) > 0) {
		stop("same abbr for different taxa: ", paste(test, collapse = ", "), call. = FALSE)
	}
	test <- duplicated(cell(X))
	if (any(test)) {
		stop("taxa are already present: ",
			paste(unique(X$taxon[ test ]), collapse = ", "), call. = FALSE)
	}

	#	taxa in use, and those that were not in use before
	key <- function (x) paste(x$abbr, x$taxon, sep = "\r")
	test <- Zr[ match(unique(key(X)), key(Zr)), ]
	Z <- Z[ !Z$abbr %in% c(species(x)$abbr, test$abbr), ]
	Z <- rbind(test, Z)
	
	X <- X[ order(match(X$plot, rownames(x)), X$layer, X$abbr), 1:4 ]
	x@species <- species(X)
	x@taxonomy <- taxonomy(Z)
	
	return(.setCombined(x, r[ -sel ]))
}
