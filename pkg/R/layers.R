#	order of vegetation layers from top to bottom, the only place where it is defined
#	names follow the README of https://github.com/kardinal-eros/vegsoup-data,
#	numbers may follow, tl0 (emergent layer) is above tl1, tl1 is above tl2
.LAYERS <- c(
	"tl", # tree layer
	"wl", # woody layers combined
	"sl", # shrub layer
	"cl", # crop layer
	"hl", # herb layer
	"fl", # field layer, below crops
	"nl", # natant plants
	"ul", # submerged plants
	"ml", # moss or cryptogam layer
	"ll", # lichen layer
	"al"  # algal layer
)

#	notation of Mucina et al. (2000, Table 1), numbers of layers increase with height
#	Latin letters are used instead of Greek ones: a, b, g and d
.LAYERS.MUCINA <- c(
	E3 = "tl", E3d = "tl0", E3g = "tl1", E3b = "tl2", E3a = "tl3",
	E2 = "sl", E2b = "sl1", E2a = "sl2",
	E1 = "hl", E1g = "hl1", E1b = "hl2", E1a = "hl3",
	E1e = "hl", E1n = "nl", E1s = "ul", # emergent, natant and submerged plants
	E0 = "ml", E0m = "ml", E0l = "ll", E0a = "al", E0al = "al"
)

#	the order of layers with other names is not known and is retained,
#	the first one is supposed to be the uppermost
.orderLayers <- function (x) {
	x <- as.character(x)
	l <- x
	i <- l %in% names(.LAYERS.MUCINA)
	l[i] <- .LAYERS.MUCINA[l[i]]
	i <- match(sub("[0-9]+$", "", l), .LAYERS)
	if (anyNA(i)) return(x)
	x[order(i, as.integer(sub("^[a-z]+", "0", l)))]
}

#	see Fischer 2015, Applied Vegetation Science 18
#l <- c(75,15,55)
#names(ll) <- c("tl1", "tl2", "sl")
#ll <- l/100

#r0 <- ((ll[1] + ll[2]) - ll[1] * ll[2]) * 100
#(r0/100 + ll[3]) - (r0/100 * ll[3])

#	layers method
".layers.Vegsoup" <- function (obj, collapse, aggregate = c("layer", "mean", "min", "max", "sum"), dec = 0, verbose = FALSE) {
	
	#	return object if mandatory arguments are missing
	if (missing(collapse) & missing(aggregate))
		return(obj@layers)	
	
	#	return object if there is nothing to do
	if (length(obj@layers) < 2) {
		if (length(collapse) > 1) {
			message("collapse of length ", length(collapse), " take first non NA element")
			collapse <- collapse[ !is.na(collapse) ][ 1 ]
		}
		if (verbose) {
			message("obj has already only a single layer: ",
			obj@layers, ", set collapse to: ", collapse)
		}	
		r <- lapply(.combined(obj), function (r) {
			r$species$layer <- rep(collapse, nrow(r$species))
			return(r)
		})
		species(obj)$layer <- collapse
		obj@layers <- collapse
		return(.setCombined(obj, r))
	}
	
	#	check argument 'aggregate' or set defaults
	if (missing(aggregate)) aggregate <- "layer" else aggregate <- match.arg(aggregate)
	
	#	argument 'collapse' missing or of length 1 (full collapse)
	if (missing(collapse) || length(collapse) == 1) {
		if (verbose) message("collapse to a single layer")
		if (missing(collapse)) { L <- "0l" } else { L <- collapse }
		L <- rep(L, length(layers(obj)))
	}
	else {
	#	'collapse' not of correct length
		stopifnot(length(collapse) <= length(layers(obj)))
	#	'collapse' satisfies basic assumptions
		stopifnot(length(collapse) == length(layers(obj)))
		L <- collapse
	}
	
	#	check 'dec' argument	
	if (is.ordinal(obj)) { 		
		if (dec == 0 & trunc(min(coverscale(obj)@lims)) == 0) {
			for (dec in 0:5) {
				if (round(min(coverscale(obj)@lims), dec) != 0) break
			}
			if (verbose) {
				message("set dec to ", dec,
					", min of coverscale(obj)@lims is ",
					min(coverscale(obj)@lims), "!")
			}	
		}
	}

	ii <- rownames(obj)	# original order
	X <- species(species(obj))
	Y <- coverscale(obj)
	
	L <- matrix(c(layers(obj), L),
		ncol = 2, nrow = length(layers(obj)),
		byrow = FALSE, dimnames = list(NULL, c("original", "collapsed")))
		
	if (verbose) print(L)
	
	#	test collapse vector, especially concerning NAs
	nas <- is.na(L[, 2])
	if (any(nas)) {
		if (verbose) message("NA in collapse, dropped all species on these layers")
		ld <- L[nas, 1] # layers to drop
		L <- L[!nas, ]
		#	if we loose dimension
		if (!is.matrix(L)) L <- t(L)
		#	drop all occurrences on these layers
		X <- X[!X$layer %in% ld, ]
	
		if (length(rownames(obj@sites)) > length(unique(X$plot))) {
			if (verbose) message("also some plots will be dropped")
		}
	}
	
	#	collapse layers of species data X
	f <- function (X, verbose = FALSE) {
		X <- X[X$layer %in% L[, 1], ]
		if (nrow(X) == 0) return(X)
		#	is there anything to calculate?
		if (length(unique(X$layer)) == 1 && any(nas)) {
			X$layer <- L[match(X$layer, L[, 1]), 2]
			return(X)
		}
		#	rounding must not remove species with low cover
		if (!is.ordinal(obj)) {
			test <- suppressWarnings(as.numeric(X$cov))
			test <- test[is.finite(test) & test > 0]
			if (length(test) > 0) {
				d <- dec
				while (round(min(test), dec) == 0 & dec < 15) dec <- dec + 1
				if (verbose & dec > d) {
					message("set dec to ", dec, ", lowest cover is ", min(test), "!")
				}
			}
		}
	
		X$layer <- factor(X$layer)
		levels(X$layer) <- L[match(levels(X$layer), L[, 1]), 2]
		X$layer <- as.character(X$layer)
		
		#	convert original abundance scale to numeric to allow calculations
		if (is.ordinal(coverscale(obj))) {
			X$cov <- ordered(X$cov, levels = Y@codes, labels = Y@lims)
			X$cov <- as.numeric(as.character(X$cov))
		}
		else {
			X$cov <- as.numeric(X$cov)
		}
		
		#	aggregate layers
		X  <- switch(aggregate,
		   mean = {
			aggregate(cov ~ plot + abbr + layer, data = X,
				FUN = mean)
		}, min = {
			aggregate(cov ~ plot + abbr + layer, data = X,
				FUN = min)				
		}, max = {
			aggregate(cov ~ plot + abbr + layer, data = X,
				FUN = max)
		}, sum = {
			aggregate(cov ~ plot + abbr + layer, data = X,
				FUN = sum)
		}, layer = {
			if (is.ordinal(coverscale(obj))) {
			aggregate(cov ~ plot + abbr + layer, data = X,
					FUN = function (x) {
						round((1 - prod(1 - x / max(Y@lims))) * max(Y@lims), dec)
					})
			}
			#	dec has been increased if low cover values demand it
			else {
				aggregate(cov ~ plot + abbr + layer, data = X,
					FUN = function (x) {
						round((1 - prod(1 - x / 100)) * 100, dec)	
						})
			}		
		})
		
		#	explicit ordering!
		X <- X[order(X$plot, X$layer, X$abbr), ]
		
		if (!is.null(Y@codes)) {
			if (any(max(X$cov) > max(Y@lims))) {
				message("\nreduced maximum aggregated abundance value to fit into limits: ",
					min(Y@lims)[1], " to ", max(Y@lims))
				X$cov[X$cov > max(Y@lims)] <- max(Y@lims)
			}
		}
	
		#	round to dec, do we really need this?
		if (dec == 0)
			X$cov <- ceiling(X$cov)
		else
			X$cov <- round(X$cov, dec)
		
		#	back convert to original abundance scale if it was character
		if (is.ordinal(coverscale(obj))) {
			X$cov <- as.character(cut(X$cov, breaks = c(0, Y@lims), labels = Y@codes))
		}
		return(X)
	}
	X <- f(X, verbose)
	#	the same for the original data of combined taxa
	r <- lapply(.combined(obj), function (r) {
		r$species <- f(r$species)
		return(r)
	})
	
	#	use replace method (keeps order of obj)
	species(obj) <- species(X)
	#	layers with other than the usual names are ordered like those they are made of
	l <- unique(L[!is.na(L[, 2]), 2])
	obj@layers <- .orderLayers(l[l %in% obj@layers])
	obj <- .setCombined(obj, r)
		
	return(invisible(obj))
}

setGeneric("layers",
	function (obj, collapse, aggregate = c("layer", "mean", "min", "max", "sum"), dec = 1, verbose = FALSE)
	standardGeneric("layers")
)

setGeneric("layers<-", function (obj, value)
	standardGeneric("layers<-")
)

setMethod("layers",
   signature(obj = "Vegsoup"),
	.layers.Vegsoup
)

setReplaceMethod("layers",
	signature(obj = "Vegsoup", value = "ANY"),
	function (obj, value) {
		if (length(value) != length(layers(obj))) {
			stop("length of value does not match length layers of object")
		}
		if (any(!layers(obj) %in% value)) {
			stop("items of value do not match layers of object",
				"\n use layers(obj, collapse = value)") 
		}
		obj@layers <- value
		if (inherits(obj, "VegsoupPartitionFidelity")) {
			#	resort what is independent of as.matrix methods
			i <- colnames(obj)
			obj@stat <- obj@stat[i, ]
			#obj@lowerCI <- obj@lowerCI[i, ]
			#obj@upperCI <- obj@upperCI[i, ]
			obj@fisher.test <- obj@fisher.test[i, ]
		}
		return(obj)
	}
)

#	return just the layer columns from species(obj)
setGeneric("layer",
	function (obj, ...)
		standardGeneric("layer"))
setMethod("layer",
   signature(obj = "Vegsoup"),
	function (obj, ...) species(obj)$layer
)

#	return just the layer columns from species(obj)
if (!isGeneric("layernumber")) {
setGeneric("layernumber",
	function (obj, ...)
		standardGeneric("layernumber"))
}		
setMethod("layernumber",
   signature(obj = "Vegsoup"),
	function (obj, ...) as.numeric(ordered(splitAbbr(obj)$layer, layers(obj)))
)
