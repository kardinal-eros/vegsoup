###	warning layers must be equal!!!
#	rbind like method to fuse objects
".bind.Vegsoup" <- function (..., deparse.level = 1) {

	allargs <- list(...)
		
	#	test if all objects have the same abundance scale
	test <- length(unique((sapply(allargs,
			function (x) coverscale(x)@name))))
	if (test != 1)
		stop("\n cover scale is not the same for all objects")
	else
		scale <- coverscale(allargs[[1]])
	
	#	test if all objects have the same distance set
	#	if FALSE fall back to default eucliden
	dist <- "euclidean"
	#	test for overlapping plot ids
	tmp <- test <- unlist(sapply(allargs, rownames))
	test <- length(test) == length(unique(test))
	if (!test) {
		error1 <- ("there are overlapping plot names")
		error2 <- message(paste(tmp[duplicated(tmp)], collapse = " "))
		stop(error1, error2)
	}

	#	species
	#	invokes	explicit ordering!
	x <- do.call("bind", sapply(allargs, species))

	#	sites
	y <- do.call("rbind", sapply(allargs, .melt, simplify = FALSE))
	y <- as.data.frame(sites(y))
	#	order y to x
	y <- y[match(unique(x$plot), rownames(y)), , drop = FALSE]

	#	taxonomy
	z <- sapply(allargs, taxonomy)
	z <- do.call("bind", z)
	
	#	geometry, transform to the coordinate reference system of the first object
	pt <- lapply(allargs, .geometry)
	crs <- st_crs(pt[[1]])
	test <- sapply(pt, function (x) is.na(st_crs(x)))
	if (any(test) && !all(test)) {
		stop("coordinate reference system is missing for some objects, ",
			"use proj4string(x) <- value", call. = FALSE)
	}
	test <- !sapply(pt, function (x) .sameCRS(st_crs(x), crs))
	if (any(test)) {
		message("transform coordinates to the reference system of the first object")
		pt[test] <- lapply(pt[test], st_transform, crs = crs)
	}
	pt <- st_sfc(unlist(lapply(pt, unclass), recursive = FALSE), crs = crs)
	#	order geometry to x
	p <- unlist(lapply(allargs, function (x) rownames(sites(x))))
	pt <- pt[match(unique(x$plot), p)]
	
	res <- new("Vegsoup",
		species = x,
		sites = .joinSites(y, pt),
		taxonomy = z,
		coverscale = scale,
		dist = dist,
		layers = as.character(unique(x$layer)),
		group = rep(integer(1), nrow(y))
		)
	return(res)
}

#	we set the generic here,
#   classes "Species", "Sites", "Taxonomy" and "SpeciesTaxonomy"
#	then define methods for their classes
#if (!isGeneric("bind")) {
setGeneric("bind",
		function (..., deparse.level = 1)
		standardGeneric("bind"),
		signature = "...")
#}

setMethod("bind",
	signature(... = "Vegsoup"),
	function (..., deparse.level = 1) { # add na.action argument
		.bind.Vegsoup(..., deparse.level = 1)	
	}
)

".bind.VegsoupPartition" <- function (..., deparse.level = 1) {
	allargs <- list(...)
	n <- length(allargs)
	k <- sapply(allargs, getK)
	p <- sapply(allargs, partitioning, simplify = FALSE)
	d <- sapply(allargs, vegdist)
	s <- sapply(allargs, decostand)
	
	if (length(unique(d)) != 1)
		warning("different values for vegdist")
	#	vector to add to partition
	a <- cumsum(k)
	a <- c(0, a[-n])
	
	#	new partitioning vector with names to restore order
	p <- unlist(sapply(seq_len(n), function (i) p[[i]] + a[i], simplify = FALSE))
	
	#	revert to Vegsoup and bind, this implies reordering!
	r <- do.call("bind", sapply(allargs, as, "Vegsoup"))
	
	#	reorder to partitioning vector
	r <- r[match(names(p), rownames(r)), ]
	
	r <- VegsoupPartition(r, method = "external", clustering = p)
	
	#	set vegdist and decostand to the most frequent
	r@dist <- names(sort(table(d), decreasing = TRUE))[1]
	r@decostand <- new("decostand", method = names(sort(table(s), decreasing = TRUE))[1])

	return(r)
}	

setMethod("bind",
	signature(... = "VegsoupPartition"),
	function (..., deparse.level = 1) { # add na.action argument
		.bind.VegsoupPartition(..., deparse.level = 1)
	}
)	