#	hidden function to check arguments sp.points and sp.polygons
".spatialPlots" <- function (obj, class, plots, proj4string) {
	if (!inherits(obj, class)) {
		stop("need an object of class ", class, call. = FALSE)
	}
	if (is.null(obj$plot)) {
		stop(class, " must have a column plot", call. = FALSE)
	}
	obj$plot <- as.character(obj$plot)
	if (anyDuplicated(obj$plot)) {
		stop("duplicated plots in ", class, call. = FALSE)
	}
	test <- setdiff(plots, obj$plot)
	if (length(test) > 0) {
		stop(class, " has no entry for plot",
			ifelse(length(test) > 1, "s: ", " "),
			paste(test, collapse = ", "), call. = FALSE)
	}
	#	do not transform, but assign if missing
	if (is.na(obj@proj4string)) obj@proj4string <- CRS(proj4string)
	return(obj)
}

Vegsoup <- function (x, y, z, coverscale, group, sp.points, sp.polygons, proj4string = "EPSG:4326", stringsAsFactors = TRUE, verbose = FALSE) {
	if (missing(x))
		stop("species are missing!")
	if (missing(y))
		stop("sites are missing!")
	if (missing(z) & !inherits(x, "SpeciesTaxonomy"))
		stop("taxonomy is missing and x is not of class SpeciesTaxonomy!")
	if (!inherits(proj4string, "character"))
		stop("proj4string must be of class 'character'")
	
	#	if arguments are not of the desired class
	#	try to promote to class
	if (!inherits(x, "Species") & !inherits(x, "SpeciesTaxonomy"))
		x <- new("Species", data = x)
	if (!inherits(y, "Sites"))
		y <- new("Sites", data = y)
	if (!missing(z)) if (!inherits(z, "Taxonomy"))
		z <- new("Taxonomy", data = z)
	if (missing(z) & inherits(x, "SpeciesTaxonomy"))
		z <- taxonomy(x)
	if (!inherits(z, "Taxonomy") & !inherits(z, "SpeciesTaxonomy"))	
		z <- new("Taxonomy", data = z)
	
	#	intersect x, y (and z)
	if (!identical(x, y)) {
		i <- intersect(x, y)
		test <- sort(unique(c(x$plot, y$plot)))
		test <- test[ !test %in% i ]
		
		warning("identical(x, y) is FALSE, ",
			"had to drop ", length(test), " plot",
			ifelse(length(test) > 1, "s: ", " "),
			paste(test, collapse = ", "), call. = FALSE)
	
		x <- x[ which(x$plot %in% i), ] # [-method for class SpeciesTaxonomy
		y <- y[ which(y$plot %in% i), ]
		
		if (inherits(x, "SpeciesTaxonomy")) {
			# we have already subsetted the object and it's slots
			z <- taxonomy(x)
			x <- species(x)
		} else {
			z <- z[ match(unique(x$abbr), z$abbr), ] # subset
		}
	}
	
	#	intersect x and z
	if (!identical(x, z) & !inherits(x, "SpeciesTaxonomy")) {
		i <- intersect(x, z)
		z <- z[ which(z$abbr %in% i), ]
		z <- z[ match(unique(x$abbr), z$abbr), ]
	}
	
	#	all identical
	if (inherits(x, "SpeciesTaxonomy")) {
		z <- taxonomy(x)
		x <- species(x)
	}
	
	#	final test	
	stopifnot(identical(x, y))
	stopifnot(identical(x, z))	
	
	#	plots in order of species
	p <- unique(x$plot)
	
	#	spatial points
	if (missing(sp.points)) {
		xy <- coordinates(y)
		d <- data.frame(plot = rownames(xy), row.names = rownames(xy),
			stringsAsFactors = FALSE)
		pt <- SpatialPointsDataFrame(xy, d, proj4string = CRS(proj4string))
	} else {
		pt <- .spatialPlots(sp.points, "SpatialPointsDataFrame", p, proj4string)
	}
	pt <- pt[ match(p, pt$plot), ]
	
	#	spatial polygons
	if (missing(sp.polygons)) {
		xy <- coordinates(pt)[, 1:2, drop = FALSE]
		rownames(xy) <- pt$plot
		#	polygons are in order of sites
		pg <- .polygonsSites(y, xy[ unique(y$plot), , drop = FALSE ],
			longlat = !isTRUE(sp::is.projected(pt)))
		pg@proj4string <- pt@proj4string
	} else {
		pg <- .spatialPlots(sp.polygons, "SpatialPolygonsDataFrame", p, proj4string)
	}
	pg <- pg[ match(p, pg$plot), ]
	
	if (!identicalCRS(pt, pg)) {
		stop("CRS of sp.points and sp.polygons must be the same", call. = FALSE)
	}
	
	#	drop coordiates from object if they are represented by sp.points
	if (missing(sp.points)) {
		y <- y[ y$variable != "longitude" & y$variable != "latitude", ]
	}
	
	#	missing values, not very rigid!
	y$value[ which(y$value == "") ] <- NA
	
	#	coerce to data.frame and order to x, there might be plots without
	#	any variables other than coordinates
	if (length(y$plot) > 0) {
		y <- as.data.frame(y)
		y <- y[ match(p, rownames(y)), , drop = FALSE ]
		rownames(y) <- p
	} else {
		y <- data.frame(row.names = p)
	}
	
	#	coverscale: the coverscale	
	if (missing(coverscale)) {
		if (verbose) {
			message("no cover scale provided")
		}
		if (is.character(x$cov)) {
			if (verbose) {
				message("interpret abundance values as character",
				"\ntry to set cover scale to default 9 point Braun-Blanquet scale")
			}
			xs <- Coverscale("braun.blanquet")
		} else {
			message("cover seems to be numeric",
			"\nset abundance scale to percentage")
			xs <- Coverscale("percentage")
		}
	} else {
		if (is.character(coverscale) & length(coverscale) == 1) {
			xs <- Coverscale(coverscale)
		} else { 
			if (inherits(coverscale, "Coverscale")) {
				xs <- coverscale
			} else {
				if (is.list(coverscale)) {
					#	problems with coerce methods will arise
					#	if setAs("list", "Coverscale") is defined
					#	currently not planned
					xs <- as(coverscale, "Coverscale")
				} else {
					stop("please supply a character, ",
						"list or object of class Coverscale", call. = FALSE)
				}
			}
		}
	}
	#	test if coverscale is ordinal
	if (is.ordinal(xs)) {
		test <- any(is.na(factor(x$cov,	xs@codes, xs@lims)))
		if (test) stop("coverscale does not match data", call. = FALSE)
	}
	#	test needed if continuous?
	if (is.continuous(xs)) {
	}
	#	grouping
	if (missing(group))	{
		group <- as.integer(rep(1, length(unique(x$plot))))
		names(group) <- unique(x$plot)
		if (verbose) {
			message("\n no grouping factor supplied,",
				"use single partition")
		}
	} else {
		if (inherits(group, "numeric")) {
			group <- as.integer(group)
			names(group) <- unique(x$plot)
		} else {
			stop("argument group must be of mode integer", call. = FALSE)
		}
	}
	
	r <- new("Vegsoup",
		species = x,
		sites = y, 
		taxonomy = z,
		coverscale = xs,
		layers = as.character(unique(x$layer)),
		decostand = new("decostand", method = NULL),
		dist = "euclidean",
		group = group,
		sp.points = pt,
		sp.polygons = pg)
		
	return(r)
}	
