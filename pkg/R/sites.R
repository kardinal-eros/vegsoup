#if (!isGeneric("sites")) {
setGeneric("sites",
	function (obj, ...)
		standardGeneric("sites")
)
#}
setMethod("sites",
	signature(obj = "Vegsoup"),
	function (obj) obj@sites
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
		obj@sites <- value
		return(obj)
	}
)
