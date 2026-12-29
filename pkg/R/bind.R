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
	
	#	retain dissimilarity and standardization if they are the same for all objects,
	#	otherwise fall back to the defaults
	dist <- unique(lapply(allargs, vegdist))
	if (length(dist) == 1) {
		dist <- dist[[1]]
	} else {
		dist <- "bray"
		warning("different values for vegdist, set to default \"bray\"", call. = FALSE)
	}
	stand <- unique(lapply(allargs, decostand))
	if (length(stand) == 1) {
		stand <- stand[[1]]
	} else {
		stand <- NULL
		warning("different values for decostand, set to default NULL", call. = FALSE)
	}
	trans <- unique(lapply(allargs, .vegtrans))
	if (length(trans) == 1) {
		trans <- trans[[1]]
	} else {
		trans <- character(0)
		warning("different values for vegtrans, set to default NULL", call. = FALSE)
	}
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
		decostand = new("decostand", method = stand, trans = trans),
		layers = .orderLayers(unique(x$layer)),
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
	s <- lapply(allargs, decostand)
	tr <- lapply(allargs, .vegtrans)
	
	if (length(unique(d)) != 1)
		warning("different values for vegdist, use the most frequent", call. = FALSE)
	if (length(unique(s)) != 1)
		warning("different values for decostand, use the most frequent", call. = FALSE)
	if (length(unique(tr)) != 1)
		warning("different values for vegtrans, use the most frequent", call. = FALSE)
	#	most frequent settings
	d <- names(sort(table(d), decreasing = TRUE))[1]
	i <- match(s, unique(s))
	s <- unique(s)[[which.max(tabulate(i))]]
	i <- match(tr, unique(tr))
	tr <- unique(tr)[[which.max(tabulate(i))]]
	#	vector to add to partition
	a <- cumsum(k)
	a <- c(0, a[-n])
	
	#	new partitioning vector with names to restore order
	p <- unlist(sapply(seq_len(n), function (i) p[[i]] + a[i], simplify = FALSE))
	
	#	revert to Vegsoup and bind, this implies reordering!
	r <- do.call("bind", lapply(allargs, function (x) {
		x <- as(x, "Vegsoup")
		x@dist <- d
		x@decostand <- new("decostand", method = s, trans = tr)
		return(x)
	}))
	
	#	reorder to partitioning vector
	r <- r[match(names(p), rownames(r)), ]
	
	r <- VegsoupPartition(r, method = "external", clustering = p)

	#	names, equal names of different objects are still different partitions
	if (any(lengths(lapply(allargs, .partitionLabels)) > 0)) {
		l <- lapply(seq_len(n), function (i) {
			if (length(.partitionLabels(allargs[[i]])) > 0) partitionNames(allargs[[i]])
			else as.character(seq_len(k[i]) + a[i])
		})
		partitionNames(r) <- make.unique(unlist(l))
	}
	
	return(r)
}	

setMethod("bind",
	signature(... = "VegsoupPartition"),
	function (..., deparse.level = 1) { # add na.action argument
		.bind.VegsoupPartition(..., deparse.level = 1)
	}
)	