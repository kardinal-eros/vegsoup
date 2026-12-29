#if (!isGeneric("outlier")) {
setGeneric("outlier",
	function (obj, ...)
		standardGeneric("outlier")
)
#}

setMethod("outlier",
	signature(obj = "Vegsoup"),
	function (obj, type = c("mccune", "wildi"), thresh = 0.2, ...) {
		if (missing(type)) {
			type <- "mccune"
		}		
		if (!missing(thresh)) {
			type <- "wildi"
		}
		else {
			thresh = 0.2
		} 
		TYPE <- c("wildi", "mccune")			
		type <- match.arg(type, TYPE, several.ok = TRUE)

		if (type == "mccune") {
			message("outlier type McCune")
			vegdist(obj) <- "bray"
			d <- as.matrix(as.dist(obj))		
			#	average dissimilarity to all other plots
			m <- rowSums(d) / (nrow(d) - 1)
			res <- m > mean(m) + 2 * sd(m)
		}	
		
		if (type == "wildi") {
			message("outlier type Wildi, threshold: ", thresh)
			#	adopted from function outly.R in package 'dave' by Otto Wildi
			#	see Wildi 2013 page ...			
			m <- as.matrix(obj)
			#	a transformation set by the user replaces the square root
			if (is.null(vegtrans(obj))) m <- m ^ 0.5
			d <- as.matrix(as.dist((1 - cor(t(m))) / 2))
			diag(d) <- 100
			nn <- apply(d, 1, min)				
			res <- nn >= thresh
			attr(res, "distances") <- nn
		}
	return(res)
	}
)