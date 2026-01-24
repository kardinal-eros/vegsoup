#if (!isGeneric("extract")) {
	setGeneric("extract", function (x, y, ...)
		standardGeneric("extract"))
#}

#if (!isGeneric("extract")) {
	setGeneric("extract", function (x, y, ...)
		standardGeneric("extract"))
#}

setMethod("extract",
	signature(x = "SpatRaster", y = "Vegsoup"),
	function(x, y, ...) {
	r <- terra::extract(x, as(y, "SpatVector"), ...)

	# terra::extract() usually returns a data.frame with an id column in the first position
	if (terra::nlyr(x) == 1L) {
		if (is.data.frame(r)) {
			if (ncol(r) == 1L) {
				# edge case: only values, no id column
				return(r[[ 1L ]])
			}
		return(r[[ 2L ]])
		}

		# fallback: if terra changes return type or user requested something special
		if (is.matrix(r) && ncol(r) >= 1L) {
			return(r[, ncol(r), drop = TRUE])
		}
		return(as.vector(r))
	}

	return(r)
	}
)

#	generic imported from terra defines: function(x)
setMethod("ext",
	signature(x = "Vegsoup"), 
	function (x){ 
		b <- bbox(x)
		e <- ext(x = c(b[ 1, ], b[ 2, ]))
		return(e) 
	}
)

#	generic imported from terra defines: function(x)
setMethod("ext",
	signature(x = "Vegsoup"), 
	function (x){ 
		b <- bbox(x)
		e <- ext(x = c(b[ 1, ], b[ 2, ]))
		return(e) 
	}
)
