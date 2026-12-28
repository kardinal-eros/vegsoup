#if (!isGeneric("sites")) {
setGeneric("sites",
	function (obj, ...)
		standardGeneric("sites")
)
#}
setMethod("sites",
	signature(obj = "Vegsoup"),
	function (obj) {
		.geometry(obj) # raises an error for old objects
		st_drop_geometry(obj@sites)
	}
)
#if (!isGeneric("sites<-")) {
setGeneric("sites<-",
	function (obj, value)
		standardGeneric("sites<-")
)
#}

#	sites<-
setReplaceMethod("sites",
	signature(obj = "Vegsoup", value = "data.frame"),
	function (obj, value) {
		#	the order of value is respected, reorder object accordingly
		sel <- match(rownames(value), rownames(obj))
		if (any(is.na(sel)) | length(sel) != nrow(obj)) {
			stop("non matching rownames not allowed")
		}
		obj <- obj[sel, ]
		#	keep the geometry
		obj@sites <- .joinSites(value, .geometry(obj))
		return(obj)
	}
)

#	replace also the geometry
setReplaceMethod("sites",
	signature(obj = "Vegsoup", value = "sf"),
	function (obj, value) {
		pt <- st_geometry(value)
		.checkPoints(pt, empty = TRUE)
		value <- st_drop_geometry(value)
		#	added by as.sf()
		if (identical(as.character(value$plot), rownames(value))) value$plot <- NULL
		sites(obj) <- value
		obj@sites <- .joinSites(value, .setCRS(pt, st_crs(pt)))
		return(obj)
	}
)
