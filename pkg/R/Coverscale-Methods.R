#	internal validity check
.validityCoverscale <- function (obj) {
	test <- is.na(
		factor(species(obj)$cov,
		levels = coverscale(obj)@codes,
		labels = coverscale(obj)@lims))
	if (any(test)) FALSE else TRUE
	#stop("coverscale does not match data", call. = FALSE)	 				
}			

#	internal function
#	if just slot 'name' differs
.identicalCoverscale <- function (x, y) {
	test1 <- length(x@codes) == length(y@codes)
	test2 <- length(x@lims) == length(y@lims)
	if (test1 & test2)
		if (all(x@codes == y@codes) & all(x@lims == y@lims)) TRUE else FALSE
	else
		FALSE
}

#	upper limits of cover classes, a class includes its upper limit
#	x: object of class Coverscale, returned in order of x@codes
#	NA for codes that are never assigned to a cover value
".upperCoverscale" <- function (x) {
	r <- .builtinCoverscale(x)
	if (!is.null(r) && !is.null(.COVERLIMITS[[r]])) {
		return(unname(.COVERLIMITS[[r]][x@codes]))
	}
	#	otherwise derived from mean covers, the first of codes with the same mean
	m <- sort(unique(x@lims))
	n <- length(m)
	#	limits used by most scales, the one next to the geometric mean of
	#	neighbours, or else the geometric mean itself
	k <- c(1, 5, 12.5, 25, 50, 75)
	u <- vapply(seq_len(n - 1), function (i) {
		gm <- sqrt(m[i] * m[i + 1])
		ki <- k[k > m[i] & k < m[i + 1]]
		if (length(ki) > 0) ki[which.min(abs(log(ki / gm)))] else gm
	}, numeric(1))
	u <- c(u, 100)[match(x@lims, m)]
	u[duplicated(x@lims)] <- NA
	return(u)
}

#	abundance grades of classes that are not defined by cover alone,
#	1: r, 2: +, 3: 1, 4: 2m of the scale of Braun-Blanquet, otherwise NA
".gradeCoverscale" <- function (x) {
	r <- .builtinCoverscale(x)
	if (!is.null(r) && !is.null(.COVERGRADES[[r]])) {
		return(unname(.COVERGRADES[[r]][x@codes]))
	}
	g <- rep(NA_real_, length(x@codes))
	#	any variant of the scale of Braun-Blanquet, also if supplied by the user
	l <- x@lims[match(c("+", "1", "3", "4", "5"), x@codes)]
	if (!anyNA(l) && all(l[1:2] <= 5) && l[3] > 25) {
		g <- match(x@codes, c("r", "+", "1", "2m"))
		g[x@lims > 5] <- NA
	}
	return(as.numeric(g))
}

#	name of a built in ordinal scale with the same codes and mean covers, or NULL
".builtinCoverscale" <- function (x) {
	#	objects saved with versions before 0.3-43 have 68 instead of 62.5
	key <- function (codes, lims) {
		sort(paste(codes, replace(lims, lims == 68, 62.5)))
	}
	r <- vapply(.COVERSCALES, function (y) {
		!is.null(y$codes) && identical(key(y$codes, y$lims), key(x@codes, x@lims))
	}, logical(1))
	if (any(r)) names(which(r))[1] else NULL
}

#	convert cover values, all scales share percentage cover as common currency
#	v: character or numeric vector, from, to: objects of class Coverscale
".convertCover" <- function (v, from, to) {
	if (is.occurrence(to)) return(rep("1", length(v)))

	if (is.ordinal(from)) {
		i <- match(v, from@codes)
		if (anyNA(i)) stop("coverscale does not match data", call. = FALSE)
		p <- from@lims[i]
	} else {
		p <- as.numeric(v)
	}

	if (is.continuous(to)) {
		if (is.continuous(from)) return(v)
		if (to@name %in% c("counts", "frequency")) {
			stop("can't convert cover classes to ", to@name, call. = FALSE)
		}
		if (to@name == "as.is") {
			p <- suppressWarnings(as.numeric(v))
			if (anyNA(p)) {
				stop("codes of scale \"", from@name, "\" are not numbers", call. = FALSE)
			}
		}
		return(as.character(p))
	}

	if (any(p > 100, na.rm = TRUE)) {
		stop("highest cover value is bigger than 100", call. = FALSE)
	}

	g <- rep(NA_real_, length(v))
	if (is.ordinal(from)) {
		#	the same scale
		if (identical(sort(paste(from@codes, from@lims)), sort(paste(to@codes, to@lims)))) {
			return(as.character(v))
		}
		g <- .gradeCoverscale(from)[i]
		#	mean covers of these classes are mere conventions and differ between
		#	scales, use the same for all
		p[!is.na(g)] <- c(0.3, 0.7, 3, 4)[g[!is.na(g)]]
	}

	#	cover class that contains the mean cover
	u <- .upperCoverscale(to)
	o <- order(u, na.last = NA)
	r <- to@codes[o][findInterval(p, u[o], left.open = TRUE) + 1]

	#	classes of abundance are matched among each other
	gt <- .gradeCoverscale(to)
	if (any(!is.na(gt))) {
		for (k in unique(g[!is.na(g)])) {
			j <- which(abs(gt - k) == min(abs(gt - k), na.rm = TRUE))
			#	the less abundant one of two equally distant grades
			j <- j[gt[j] == min(gt[j])]
			j <- j[which.min(abs(to@lims[j] - c(0.3, 0.7, 3, 4)[k]))]
			r[which(g == k)] <- to@codes[j]
		}
	}
	return(r)
}

#	table of codes in one scale and the corresponding codes in another one
crosswalk <- function (from, to) {
	f <- function (x) {
		if (inherits(x, "Vegsoup")) return(coverscale(x))
		if (is.character(x)) return(Coverscale(x))
		if (inherits(x, "Coverscale")) return(x)
		stop("need a Coverscale object or the name of a scale", call. = FALSE)
	}
	from <- f(from)
	to <- f(to)
	if (!is.ordinal(from)) {
		stop("scale \"", from@name, "\" has no codes", call. = FALSE)
	}
	r <- .convertCover(from@codes, from, to)
	data.frame(
		from = from@codes,
		from.cover = from@lims,
		to = r,
		to.cover = if (is.ordinal(to)) {
			to@lims[match(r, to@codes)]
		} else {
			if (is.occurrence(to)) NA_real_ else as.numeric(r)
		},
		stringsAsFactors = FALSE)
}

Coverscale <- function (name, codes, lims) {
	if (missing(name)) {
		cat("builtin coverscales are:\n",
		paste(names(.COVERSCALES), collapse = "\n"))
	}
	else {
		if (missing(codes) & missing(lims)) {
			r <- .COVERSCALES[[match.arg(name, names(.COVERSCALES))]]
		}
		else {
			if (missing(codes) | missing(lims))	{
				stop("need both codes and lims", call. = FALSE)
			}
			else {
				if (length(codes) != length(lims)) {
					stop("length of codes and lims are not the same", call. = FALSE)
				}
				else {
					r <- list(
						name = as.character(name),
						codes = as.character(codes),
						lims = as.numeric(lims))	
				}
			}
		}		
	r <- as(r, "Coverscale")
	
	#	order to lims
	if (! is.null(r@lims)) {		
		i <- order(r@lims)
		r@codes <- r@codes[i]
		r@lims <- r@lims[i]
	}
	return(r)
	}
}

#	vegan defines:
#	coverscale(x, scale=c("Braun.Blanquet", "Domin", "Hult", "Hill",
#	"fix","log"), maxabund, character = TRUE)


#if (!isGeneric("coverscale")) {
setGeneric("coverscale",
	function (x, scale = c("Braun.Blanquet", "Domin", "Hult", "Hill",
	"fix","log"), maxabund, character = TRUE)
	standardGeneric("coverscale"))
#}

#if (!isGeneric("coverscale <-")) {
setGeneric("coverscale<-",
	function (x, value)
		standardGeneric("coverscale<-")
)
#}

#if (!isGeneric("is.ordinal")) {
setGeneric("is.ordinal", function (x)
	standardGeneric("is.ordinal"))
#}

#if (!isGeneric("is.continuous")) {
setGeneric("is.continuous", function (x)
	standardGeneric("is.continuous"))
#}

#if (!isGeneric("is.occurrence")) {
setGeneric("is.occurrence", function (x)
	standardGeneric("is.occurrence"))
#}

setMethod("is.ordinal",
	signature(x = "Coverscale"),
	function (x) {
  		!is.null(x@codes) & !is.null(x@codes)
	}
)

setMethod("is.continuous",
	signature(x = "Coverscale"),
	function (x) {
  		is.null(x@codes) & is.null(x@codes)
	}
)

setMethod("is.occurrence",
	signature(x = "Coverscale"),
	function (x) {
  		x@name == "pa"
	}
)

#setMethod("show",
#  signature(object = "Coverscale"),
#	function (object) {
#			print(paste("cover scale:", object@name))
#			print(rbind(codes = object@codes, lims = object@lims), quote = FALSE)
#	}
#)
#	removeMethod("show", "Coverscale")

setMethod("is.continuous",
	signature(x = "Vegsoup"),
	function (x) {
  		is.continuous(coverscale(x))   	
	}
)

setMethod("is.ordinal",
	signature(x = "Vegsoup"),
	function (x) {
  		is.ordinal(coverscale(x))   	
	}
)

setMethod("is.occurrence",
	signature(x = "Vegsoup"),
	function (x) {
  		is.occurrence(coverscale(x))
	}
)

#	misspelled name used in versions up to 0.2-11
is.occurence <- function (x) {
	.Deprecated("is.occurrence")
	is.occurrence(x)
}


setMethod("coverscale",
	signature(x = "Vegsoup"),
	function (x) {
  		x@coverscale   	
	}
)

#	needs cover scale conversion 
setReplaceMethod("coverscale",
	signature(x = "Vegsoup", value = "Coverscale"),
	function (x, value) {

		ss <- .identicalCoverscale(coverscale(x), value) # same, same
		pa <- is.occurrence(value)						 # presence/absence
		#	the same for the original data of combined taxa
		r0 <- lapply(.combined(x), function (r) {
			y <- as(x, "Vegsoup")
			y@species <- species(r$species)
			y@sites <- y@sites[match(unique(r$species$plot), rownames(y@sites)), ]
			y@layers <- unique(r$species$layer)
			y@taxonomy <- taxonomy(r$taxonomy)
			r$species <- species(species(suppressMessages(`coverscale<-`(y, value))))
			return(r)
		})
		
		if (ss)	x@coverscale@name <- value@name
		
		if (pa) {
			species(x)$cov <- "1"
			x@coverscale <- value
		}

		if (!ss & !pa) {
			if (is.occurrence(x)) {
				warning("cover can't be derived from presence/absence, ",
					"all occurrences are taken as 1 percent", call. = FALSE)
			}
			x@species$cov <- .convertCover(species(x)$cov, coverscale(x), value)
			x@coverscale <- value
			message("transformed cover values!")
		}
	return(.setCombined(x, r0))
	}
)

setReplaceMethod("coverscale",
	signature(x = "Vegsoup", value = "character"),
	function (x, value) {		
		COVERSCALES <- names(.COVERSCALES) # defined in Class-Coverscale.R		 
	   	value <- match.arg(value, COVERSCALES, several.ok = TRUE)		
		value <- as(.COVERSCALES[[match.arg(value, COVERSCALES)]], "Coverscale")
		
		coverscale(x) <- value
			
		return(x)		
	}
)
  
#if (!isGeneric("BraunBlanquetReduce")) {
setGeneric("BraunBlanquetReduce",
	function (x)
		standardGeneric("BraunBlanquetReduce")
)
#}

setMethod("BraunBlanquetReduce",
	signature(x = "Vegsoup"),
	function (x) {	
		coverscale(x) <- Coverscale("braun.blanquet2")
		return(x)
	}
)
